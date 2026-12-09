#!/usr/bin/env python3
"""Pre-registered per-target value-of-information on the captured official draws.

For each applicable measurement, 200 simulated outcomes are drawn (seed 43) and
only that target is re-simulated, restoring the catalogue-order RNG state so
other planets keep their baseline scores. See PRERREGISTRO_VOI.md.
"""
import json
import os
import pickle
import sys
import time
import warnings

warnings.filterwarnings("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import numpy as np
import pandas as pd

from config import (
    ALL_TARGETS, DP_THRESH, DRANK_THRESH, ELT_TOP10, JWST_TOP10, N_DRAWS,
    N_OBS, OFFICIAL_ROCKY, RUNS, SEED_MEAS, SIG_FLOOR, SIG_FRAC, SIG_HI,
    TAB, THR,
)
from official import assert_snapshot, import_official
from patch_simulate import patched_simulate
from ranking import ranks_from_matrix, splice_and_score


def applicability(radius_measured, mass_source, age_known):
    """Return the measurement keys allowed for this target (PRERREGISTRO_VOI.md §4)."""
    out = []
    if not bool(radius_measured):
        out.append("radius")
    if str(mass_source) in ("msini", "mr"):
        out.append("mass")
    if int(age_known) == 0:
        out.append("age")
    return out


def sigma_of(kind, x_true):
    """1σ fallback already used by official split_normal for measured values."""
    sig = SIG_FRAC[kind] * float(x_true)
    lo = SIG_FLOOR[kind]
    if lo is not None:
        sig = max(sig, lo)
    return sig


def clip_obs(kind, x):
    lo = SIG_FLOOR[kind]
    hi = SIG_HI[kind]
    if lo is not None:
        x = max(x, lo)
    if hi is not None:
        x = min(x, hi)
    return x


def latent_key(kind):
    return {"radius": "rpR", "mass": "mpR", "age": "age"}[kind]


def update_row(row, kind, x_obs, sig):
    """Return a copy of the official prepared row with the measurement filled in."""
    # NASA-style split errors: err1 is the upper (+) side, err2 the lower (-) side.
    if kind == "radius":
        return row._replace(radius_measured=True, pl_rade=x_obs, pl_radeerr1=sig, pl_radeerr2=-sig)
    if kind == "mass":
        return row._replace(mass_mode="measured", pl_bmasse=x_obs, pl_bmasseerr1=sig, pl_bmasseerr2=-sig)
    if kind == "age":
        return row._replace(st_age=x_obs, st_ageerr1=sig, st_ageerr2=-sig)
    raise ValueError(kind)


def load_facility_matrix(pack, facility):
    fv = 1 if facility == "JWST" else 0
    sel = pack["transiting"] == fv
    return pack["M"][sel], pack["planet"][sel]


def main():
    assert_snapshot()
    u, v6 = import_official()
    u.V3["snr_thr"] = THR
    P = {**u.V3, **v6.V6}
    cfg = dict(v6.CFG_V6)
    v6.simulate_planet_v6 = patched_simulate(v6)

    draws = np.load(os.path.join(RUNS, "baseline_rocky_draws.npz"))
    latfile = np.load(os.path.join(RUNS, "baseline_target_latents.npz"), allow_pickle=True)
    with open(os.path.join(RUNS, "baseline_rng_states.pkl"), "rb") as fh:
        rng_states = pickle.load(fh)
    prepared = pd.read_pickle(os.path.join(RUNS, "baseline_prepared_rows.pkl"))
    fac = pd.read_csv(os.path.join(TAB, "baseline_facility_ranks.csv"))
    # Official metadata flags used by the applicability rule.
    rel = pd.read_csv(OFFICIAL_ROCKY).set_index("planet")

    # Rebuild a namedtuple for each target from the prepared catalogue (same
    # fields as the official itertuples row used in the capture loop).
    rows_by_name = {row.pl_name: row for row in prepared.itertuples()}

    meas_rng = np.random.default_rng(SEED_MEAS)
    records = []
    t0 = time.time()
    n_done = 0

    for planet in ALL_TARGETS:
        facility = "JWST" if planet in JWST_TOP10 else "ELT"
        flags = rel.loc[planet]
        kinds = applicability(flags.radius_measured, flags.mass_source, flags.age_known)
        base = fac[(fac.facility == facility) & (fac.planet == planet)].iloc[0]
        p0 = float(base.P_top10_fac)
        r0 = float(base.rank_med_fac)
        M_fac, names_fac = load_facility_matrix(draws, facility)
        state = rng_states[planet]
        row0 = rows_by_name[planet]
        lat = {
            "rpR": latfile[planet + "__rpR"],
            "mpR": latfile[planet + "__mpR"],
            "age": latfile[planet + "__age"],
        }
        for kind in ("radius", "mass", "age"):
            if kind not in kinds:
                continue
            dP, dR = [], []
            enter_leave = 0
            x_all = lat[latent_key(kind)]
            for _s in range(N_OBS):
                # Truth = a baseline draw, then a noisy observation (PRERREGISTRO_VOI.md §5–6).
                k = int(meas_rng.integers(0, N_DRAWS))
                x_true = float(x_all[k])
                sig_true = sigma_of(kind, x_true)
                x_obs = clip_obs(kind, x_true + sig_true * meas_rng.standard_normal())
                sig_obs = sigma_of(kind, x_obs)
                row = update_row(row0, kind, x_obs, sig_obs)
                rng = np.random.default_rng()
                rng.bit_generator.state = state
                out = v6.simulate_planet_v6(row, N_DRAWS, rng, cfg=cfg, P=P, keep_draws=True)
                new = np.asarray(out["rocky"]["_draws"], dtype=np.float64)
                p1, r1 = splice_and_score(M_fac, names_fac, planet, new)
                dP.append(p1 - p0)
                dR.append(r1 - r0)
                left = (r0 <= 10) != (r1 <= 10)
                enter_leave += int(left)
            dP = np.asarray(dP)
            dR = np.asarray(dR)
            rec = dict(
                planet=planet, facility=facility, measurement=kind,
                P_top10_base=p0, rank_med_base=r0,
                E_dP=float(dP.mean()), E_abs_dP=float(np.abs(dP).mean()),
                sd_dP=float(dP.std(ddof=1)),
                E_dR=float(dR.mean()), E_abs_dR=float(np.abs(dR).mean()),
                sd_dR=float(dR.std(ddof=1)),
                frac_abs_dP_ge_0p05=float((np.abs(dP) >= 0.05).mean()),
                frac_abs_dR_ge_2=float((np.abs(dR) >= 2).mean()),
                frac_enter_leave_top10=float(enter_leave / N_OBS),
                N_obs=N_OBS,
            )
            rec["decision_relevant"] = bool(
                rec["E_abs_dP"] >= DP_THRESH or rec["E_abs_dR"] >= DRANK_THRESH
            )
            records.append(rec)
            n_done += 1
            print(
                f"{planet} {kind}: E|dP|={rec['E_abs_dP']:.3f} E|dR|={rec['E_abs_dR']:.2f} "
                f"relevant={rec['decision_relevant']} ({time.time()-t0:.0f}s)",
                flush=True,
            )

    out = pd.DataFrame.from_records(records)
    out.to_csv(os.path.join(TAB, "voi_por_objetivo.csv"), index=False)
    summary = dict(
        n_pairs=int(len(out)),
        n_relevant=int(out.decision_relevant.sum()),
        seconds=round(time.time() - t0, 1),
        seed_meas=SEED_MEAS, N_obs=N_OBS,
        rule="E|dP|>=0.05 or E|dR|>=2",
    )
    json.dump(summary, open(os.path.join(RUNS, "voi_summary.json"), "w"), indent=2)
    print(json.dumps(summary), flush=True)


if __name__ == "__main__":
    main()
