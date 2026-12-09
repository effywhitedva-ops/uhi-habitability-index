#!/usr/bin/env python3
"""Capture the official main 5σ rocky realisations and the RNG state of each target.

Why a local loop instead of calling run_v6 as a black box: we must restore the
catalogue-order generator when we later re-simulate one target, and run_v6 does
not expose that state. The loop is the official one (prepare, _tiers, seed 42,
simulate_planet_v6, metadata, finalize) plus two extra saves. A bit-identity
check against the released rocky CSV is required before any VoI is interpreted.
"""
import json
import os
import sys
import time
import warnings

warnings.filterwarnings("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import numpy as np
import pandas as pd

from config import (
    ALL_TARGETS, CLONE, ELT_TOP10, FIG, JWST_TOP10, N_DRAWS, OFFICIAL_ROCKY,
    RUNS, SEED_MODEL, SNAP, TAB, THR,
)
from official import assert_snapshot, clone_commit, import_official
from patch_simulate import patched_simulate
from ranking import facility_ranks


def main():
    os.makedirs(RUNS, exist_ok=True)
    os.makedirs(TAB, exist_ok=True)
    assert_snapshot()
    u, v6 = import_official()
    commit = clone_commit()
    print("clone_commit", commit, flush=True)

    # Official production configuration (same as run_uhi_v6.py --variant main --thr 5).
    u.V3["snr_thr"] = THR
    P = {**u.V3, **v6.V6}
    cfg = dict(v6.CFG_V6)

    v6.simulate_planet_v6 = patched_simulate(v6)

    t0 = time.time()
    df = pd.read_csv(SNAP)
    d = v6._tiers(v6.prepare(df))
    names_in = set(d.pl_name)
    missing = [p for p in ALL_TARGETS if p not in names_in]
    if missing:
        raise SystemExit(f"Target names not in the prepared snapshot; stopping: {missing}")

    rng = np.random.default_rng(SEED_MODEL)
    rows = {}
    draws = {}
    latents = {}  # planet -> {rpR, mpR, age, evid}
    rng_states = {}
    index_of = {}  # planet -> row index in the official visit order (keys of draws)

    n_planets = len(d)
    for i, row in enumerate(d.itertuples()):
        name = row.pl_name
        if name in names_in and name in ALL_TARGETS:
            # Save the generator *before* this planet consumes it, so a later
            # one-planet re-simulation sees the same stream.
            rng_states[name] = rng.bit_generator.state
        res = v6.simulate_planet_v6(row, N_DRAWS, rng, cfg=cfg, P=P, keep_draws=True)
        meta = dict(
            planet=name, host=row.hostname, method=row.discoverymethod,
            transiting=int(row.tran_flag), tier=row.tier, tier_vector=v6.TIER_VECTOR,
            mass_source=row.mass_mode,
            controversial=int(row.pl_controv_flag) if np.isfinite(row.pl_controv_flag) else 0,
            st_teff=row.st_teff, st_mass=row.st_mass, sy_dist=row.sy_dist,
            age_known=int(np.isfinite(row.st_age)),
            dens_ok=bool(row.dens_ok), radius_measured=bool(row.radius_measured),
        )
        if name in ALL_TARGETS:
            index_of[name] = i
            lat = (res.get("rocky") or {}).get("_latents")
            if not lat:
                raise SystemExit(f"No rocky latents captured for target {name}")
            latents[name] = lat
        for b, o in res.items():
            o = dict(o)
            o.update(meta)
            if "_draws" in o and o["_draws"] is not None:
                draws.setdefault(b, {})[i] = np.asarray(o.pop("_draws"), dtype=np.float32)
            o.pop("_latents", None)
            rows.setdefault(b, []).append(o)
        if i % 500 == 0:
            print(f"capture {i}/{n_planets} {time.time()-t0:.0f}s", flush=True)

    strict = dict(cfg) != dict(v6.CFG_COMPAT)
    res = {b: v6.finalize(rows[b], draws.get(b, {}), True, strict) for b in rows}
    seconds = time.time() - t0
    print(f"capture finished in {seconds:.1f}s", flush=True)

    # Bit-identity of released summaries (UHI_rank, P_alive, pooled P_top10, rank_med).
    rel = pd.read_csv(OFFICIAL_ROCKY)
    new = res["rocky"]
    m = rel.merge(new, on="planet", suffixes=("_rel", "_new"))
    if not (len(m) == len(rel) == len(new)):
        raise SystemExit(f"Row-count mismatch vs official CSV: rel={len(rel)} new={len(new)} merge={len(m)}")
    check = {}
    for c in ["UHI_rank", "P_alive", "P_top10", "rank_med"]:
        check[c] = float(np.nanmax(np.abs(m[c + "_rel"] - m[c + "_new"])))
    if any(v > 1e-12 for v in check.values()):
        raise SystemExit(f"Baseline does not match the released rocky CSV; stopping. {check}")

    # Facility-specific ranks from the captured rocky draws (definition of topN_membership_v61.py).
    rocky_draws = draws["rocky"]
    planets = np.array([r["planet"] for r in rows["rocky"]])
    transiting = np.array([r["transiting"] for r in rows["rocky"]])
    fac = facility_ranks(rocky_draws, planets, transiting, rel)
    # Nominal top-10 set and order by UHI_rank on each facility list.
    order_ok = {}
    for fac_name, expected in ("JWST", JWST_TOP10), ("ELT", ELT_TOP10):
        sub = fac[fac["facility"] == fac_name].sort_values("UHI_rank", ascending=False)
        top = list(sub.head(10)["planet"])
        order_ok[fac_name] = top
        if top != expected:
            raise SystemExit(
                f"Facility {fac_name} nominal top-10 does not match the manuscript tables: {top}"
            )

    # Persist arrays and a slim table of target metadata / applicability.
    os.makedirs(RUNS, exist_ok=True)
    idx = np.array(sorted(rocky_draws))
    M = np.vstack([rocky_draws[i] for i in idx])
    pl = planets[idx]
    tr = transiting[idx]
    np.savez_compressed(
        os.path.join(RUNS, "baseline_rocky_draws.npz"),
        M=M.astype(np.float32), planet=pl, transiting=tr,
    )
    # Target latents: arrays of length n_draws.
    latent_path = os.path.join(RUNS, "baseline_target_latents.npz")
    pack = {}
    for name, lat in latents.items():
        pack[name + "__rpR"] = lat["rpR"]
        pack[name + "__mpR"] = lat["mpR"]
        pack[name + "__age"] = lat["age"]
        pack[name + "__evid"] = np.array(lat["evid"])
    np.savez_compressed(latent_path, **pack)
    import pickle
    with open(os.path.join(RUNS, "baseline_rng_states.pkl"), "wb") as fh:
        pickle.dump(rng_states, fh, protocol=4)
    # Prepared rows of every planet (needed to rebuild the official itertuples row
    # when we re-simulate one target). The file is local to this folder, not the clone.
    d.to_pickle(os.path.join(RUNS, "baseline_prepared_rows.pkl"))
    meta = dict(
        commit=commit, seconds=round(seconds, 1),
        identity_vs_official_csv=check,
        nominal_top10=order_ok,
        n_planets=int(n_planets), n_draws=N_DRAWS, seed=SEED_MODEL, thr=THR,
        clone=CLONE,
    )
    json.dump(meta, open(os.path.join(RUNS, "baseline_validation.json"), "w"), indent=2)
    fac.to_csv(os.path.join(TAB, "baseline_facility_ranks.csv"), index=False)
    print(json.dumps(meta, default=str), flush=True)


if __name__ == "__main__":
    main()
