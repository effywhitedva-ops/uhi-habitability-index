"""Pre-registered comparison of UHI transmission SNR vs PandExo NIRISS SOSS.

Follows PRERREGISTRO_ETC.md exactly:
- ten JWST rocky 5σ top-10 targets, snapshot point estimates;
- NIRISS SOSS order 1, PandExo/Pandeia defaults (same for every planet);
- n_tr = max(1, min(10, round(365.25/P)));
- SNR of a 2-scale-height feature, 10 equal-log-λ boxes, ETC noise only
  (UHI's 20 ppm floor is not added on the ETC side);
- Spearman ρ and the agreement rule are applied only if all ten SNRs are finite.

If a target fails (saturation, missing input, engine error), the failure is
recorded and the run continues; the agreement label is then withheld.
"""
from __future__ import annotations

import json
import os
import sys
import time
import traceback

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from config import FIG, JWST_TOP10, RUNS, SNAP, TAB
from etc_uhi_snr import a_au_from_row, ntr_preregistered
from official import assert_snapshot, import_official

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
INST = "NIRISS SOSS"
N_BINS = 10
MUS = (28.0, 44.0)
# Package-test saturation (exo_input.json leaves sat_level null, which cannot run).
# Same values for every planet; not optimized per target (PRERREGISTRO_ETC.md §4.1).
SAT_LEVEL = 100.0
SAT_UNIT = "%"
BASELINE = 1.0
BASELINE_UNIT = "frac"  # template default in exo_input.json: equal in/out time
NOISE_FLOOR = 0.0  # do not impose UHI's 20 ppm floor on the ETC side


def logg_cgs_from_mr(u, st_mass, st_rad):
    """log10 g (cgs) from snapshot stellar mass and radius.

    The snapshot has no st_logg column. Phoenix atmospheres need log g; this is
    a conversion of catalogue M and R with official G, Msun, Rsun, not an
    imputed magnitude or an invented surface gravity.
    """
    g_si = u.G * st_mass * u.MSUN / (st_rad * u.RSUN) ** 2
    return float(np.log10(g_si * 100.0))  # m s^-2 → cm s^-2


def t14_seconds(u, per_d, rs, a_au):
    """Official obs_v6 transit duration (hours) converted to seconds."""
    t14_h = per_d * 24 / np.pi * np.arcsin(np.clip(rs * u.RSUN / (a_au * u.AU), 0, 1))
    return float(t14_h * 3600.0)


def feature_amplitude(u, P, rp, rs, teq, g, mu):
    """A = n_H * 2 H Rp / Rstar^2, official constants, n_H from V3."""
    H = u.KB * teq / (mu * u.MH * g)
    return P["n_H"] * 2 * H * rp * u.REARTH / (rs * u.RSUN) ** 2, H


def soSS_order1_range(jdi):
    """Science band of NIRISS SOSS order 1 as reported by the installed tool."""
    thru = jdi.get_thruput(INST, niriss=1)
    wave = np.asarray(thru["wave"], dtype=float)
    pce = np.asarray(thru["pce"], dtype=float)
    good = np.isfinite(wave) & np.isfinite(pce) & (pce > 0)
    if good.sum() < 2:
        raise RuntimeError("PandExo get_thruput('NIRISS SOSS', niriss=1) returned no positive PCE")
    wmin, wmax = float(wave[good].min()), float(wave[good].max())
    return wmin, wmax


def ivar_sigma(sig):
    """Uncertainty on the inverse-variance weighted mean depth in a box."""
    sig = np.asarray(sig, dtype=float)
    sig = sig[np.isfinite(sig) & (sig > 0)]
    if sig.size == 0:
        return np.nan
    return float(1.0 / np.sqrt(np.sum(1.0 / sig ** 2)))


def bin_sigmas(wave, sigma, wmin, wmax, n_bins=N_BINS):
    """10 equal-width boxes in log λ over the documented SOSS order-1 band."""
    edges = np.logspace(np.log10(wmin), np.log10(wmax), n_bins + 1)
    sigs = []
    counts = []
    for i in range(n_bins):
        lo, hi = edges[i], edges[i + 1]
        # Last bin is closed on the right so wmax is included.
        if i == n_bins - 1:
            mask = (wave >= lo) & (wave <= hi)
        else:
            mask = (wave >= lo) & (wave < hi)
        sigs.append(ivar_sigma(sigma[mask]))
        counts.append(int(np.isfinite(sigma[mask]).sum()))
    return np.array(sigs, dtype=float), np.array(counts), edges


def snr_from_boxes(A, sig_boxes):
    if not np.all(np.isfinite(sig_boxes)) or not np.isfinite(A) or A <= 0:
        return np.nan
    return float(np.sqrt(np.sum((A / sig_boxes) ** 2)))


def configure_env():
    """Set pandeia_refdata, PSF_DIR, PYSYN_CDBS if the caller has not."""
    data = os.path.join(ROOT, "etc_data")
    os.environ.setdefault("pandeia_refdata", os.path.join(data, "pandeia_data-2026.7-jwst"))
    # 2026.7 tarball unpacks as pandeia_psfs-2026.7rc1-jwst; VERSION_PSF is 2026.7.
    os.environ.setdefault("PSF_DIR", os.path.join(data, "pandeia_psfs-2026.7rc1-jwst"))
    if "PYSYN_CDBS" not in os.environ:
        for cand in (
            os.path.join(data, "synphot", "grp", "redcat", "trds"),
            os.path.join(data, "synphot", "cdbs"),
            os.path.join(data, "synphot"),
        ):
            if os.path.isdir(cand):
                os.environ["PYSYN_CDBS"] = cand
                break


def build_exo_dict(jdi, u, row, ntr, t14_s, logg):
    """Fill a PandExo exo dict from the snapshot; defaults not per-planet tweaks."""
    exo = jdi.load_exo_dict()  # empty template, no ExoMAST call
    exo["star"]["type"] = "phoenix"
    exo["star"]["temp"] = float(row.st_teff)
    exo["star"]["metal"] = float(row.st_met)
    exo["star"]["logg"] = float(logg)
    exo["star"]["mag"] = float(row.sy_jmag)
    exo["star"]["jmag"] = float(row.sy_jmag)
    exo["star"]["ref_wave"] = 1.25  # J band, as prerregistro §3
    exo["star"]["radius"] = float(row.st_rad)
    exo["star"]["r_unit"] = "R_sun"
    # Constant transit depth: noise on depth is what we need, not a model grid.
    exo["planet"]["type"] = "constant"
    exo["planet"]["radius"] = float(row.pl_rade)
    exo["planet"]["r_unit"] = "R_earth"
    exo["planet"]["f_unit"] = "rp^2/r*^2"
    exo["planet"]["transit_duration"] = t14_s
    exo["planet"]["td_unit"] = "s"
    exo["observation"]["sat_level"] = SAT_LEVEL
    exo["observation"]["sat_unit"] = SAT_UNIT
    exo["observation"]["noccultations"] = int(ntr)
    exo["observation"]["R"] = None  # native pixels; we bin to 10 log boxes ourselves
    exo["observation"]["baseline"] = BASELINE
    exo["observation"]["baseline_unit"] = BASELINE_UNIT
    exo["observation"]["noise_floor"] = NOISE_FLOOR
    return exo


def run_one(jdi, u, P, row, wmin, wmax, outdir):
    name = str(row.pl_name)
    rec = {"planet": name, "ok": False, "error": ""}
    needed = ["pl_rade", "pl_bmasse", "pl_orbper", "st_rad", "st_teff", "st_mass",
              "st_met", "sy_jmag", "pl_eqt"]
    missing = [c for c in needed if not np.isfinite(row[c])]
    if missing:
        rec["error"] = f"missing snapshot fields: {missing}"
        return rec, None
    ntr = ntr_preregistered(float(row.pl_orbper))
    a_au = a_au_from_row(u, float(row.pl_orbper), float(row.st_mass))
    t14_s = t14_seconds(u, float(row.pl_orbper), float(row.st_rad), a_au)
    logg = logg_cgs_from_mr(u, float(row.st_mass), float(row.st_rad))
    g = u.G * float(row.pl_bmasse) * u.MEARTH / (float(row.pl_rade) * u.REARTH) ** 2
    teq = float(row.pl_eqt)
    rec.update(
        ntr=ntr, t14_s=t14_s, logg_cgs=logg, a_au=a_au, g_si=g, pl_eqt=teq,
        sy_jmag=float(row.sy_jmag), st_teff=float(row.st_teff), st_met=float(row.st_met),
        wmin=wmin, wmax=wmax,
    )
    exo = build_exo_dict(jdi, u, row, ntr, t14_s, logg)
    t0 = time.time()
    result = jdi.run_pandexo(exo, [INST], save_file=False, verbose=False)
    rec["runtime_s"] = round(time.time() - t0, 3)
    # run_pandexo with a one-element instrument list returns that mode's dict,
    # or a mapping keyed by the mode name; accept both.
    if isinstance(result, dict) and INST in result and "FinalSpectrum" not in result:
        result = result[INST]
    if not isinstance(result, dict) or "FinalSpectrum" not in result:
        rec["error"] = f"unexpected PandExo return keys: {list(result)[:20] if isinstance(result, dict) else type(result)}"
        return rec, result
    fs = result["FinalSpectrum"]
    wave = np.asarray(fs["wave"], dtype=float)
    # error_no_floor lives on the raw pack; error_w_floor == error_no_floor when floor=0
    raw = result.get("RawData") or result.get("rawstuff") or {}
    if "error_no_floor" in fs:
        sigma = np.asarray(fs["error_no_floor"], dtype=float)
    elif isinstance(raw, dict) and "error_no_floor" in raw:
        sigma = np.asarray(raw["error_no_floor"], dtype=float)
    else:
        sigma = np.asarray(fs.get("error_w_floor"), dtype=float)
    rec["n_native"] = int(np.isfinite(wave).sum())
    rec["n_finite_sigma"] = int((np.isfinite(sigma) & (sigma > 0)).sum())
    rec["n_saturated"] = int(np.asarray(fs.get("full_saturation_mask", []), dtype=bool).sum()) if "full_saturation_mask" in fs else None
    sig_boxes, counts, edges = bin_sigmas(wave, sigma, wmin, wmax, N_BINS)
    rec["bin_counts"] = counts.tolist()
    rec["sigma_boxes"] = [None if not np.isfinite(s) else float(s) for s in sig_boxes]
    snrs = []
    for mu in MUS:
        A, H = feature_amplitude(u, P, float(row.pl_rade), float(row.st_rad), teq, g, mu)
        rec[f"A_mu{int(mu)}"] = float(A)
        rec[f"H_m_mu{int(mu)}"] = float(H)
        rec[f"SNR_ETC_mu{int(mu)}"] = snr_from_boxes(A, sig_boxes)
        snrs.append(rec[f"SNR_ETC_mu{int(mu)}"])
    rec["SNR_ETC"] = float(np.mean(snrs)) if np.all(np.isfinite(snrs)) else np.nan
    # Diagnostic white-light feature SNR from the same native errors (not a PandExo keyword).
    sig_w = ivar_sigma(sigma)
    rec["sigma_white"] = sig_w
    rec["SNR_ETC_white_diag"] = float(np.mean([
        (rec[f"A_mu{int(mu)}"] / sig_w) if np.isfinite(sig_w) and sig_w > 0 else np.nan
        for mu in MUS
    ]))
    timing = result.get("timing") or result.get("Timing") or {}
    # Keep a few instrument-setting annotations, same defaults for every planet.
    for k in (
        "APT: Num Groups per Integration",
        "Num Groups per Integration",
        "Number of Transits",
        "Transit Duration (s)",
        "On-source time (sec)",
    ):
        if k in timing:
            rec[f"timing::{k}"] = timing[k]
    rec["ok"] = bool(np.isfinite(rec["SNR_ETC"]))
    if not rec["ok"]:
        rec["error"] = rec["error"] or "SNR_ETC not finite (empty or saturated log-λ boxes)"
    # Persist native spectrum for audit, not for post-hoc rescoring.
    safe = name.replace(" ", "_")
    np.savez(
        os.path.join(outdir, f"etc_native_{safe}.npz"),
        wave=wave, sigma=sigma, edges=edges, sig_boxes=sig_boxes, counts=counts,
    )
    return rec, result


def spearman(x, y):
    """Spearman rank correlation (average ranks for ties), no SciPy required."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    rx = pd.Series(x).rank(method="average").to_numpy()
    ry = pd.Series(y).rank(method="average").to_numpy()
    if np.std(rx) == 0 or np.std(ry) == 0:
        return np.nan
    return float(np.corrcoef(rx, ry)[0, 1])


def main():
    configure_env()
    os.makedirs(RUNS, exist_ok=True)
    os.makedirs(TAB, exist_ok=True)
    os.makedirs(FIG, exist_ok=True)
    native_dir = os.path.join(RUNS, "etc_native")
    os.makedirs(native_dir, exist_ok=True)

    # Import PandExo only after env vars are set so synphot/pandeia see the data.
    import pandexo.engine.justdoit as jdi
    from importlib.metadata import version as pkg_version

    assert_snapshot()
    u, v6 = import_official()
    P = {**u.V3, **v6.V6}

    versions = {
        "pandeia.engine": pkg_version("pandeia.engine"),
        "pandexo.engine": pkg_version("pandexo.engine"),
        "pandeia_refdata": os.environ.get("pandeia_refdata"),
        "PSF_DIR": os.environ.get("PSF_DIR"),
        "PYSYN_CDBS": os.environ.get("PYSYN_CDBS"),
        "INST": INST,
        "sat_level": SAT_LEVEL,
        "sat_unit": SAT_UNIT,
        "baseline": BASELINE,
        "baseline_unit": BASELINE_UNIT,
        "noise_floor": NOISE_FLOOR,
        "R": None,
    }
    try:
        import pandeia.engine as pe
        if hasattr(pe, "pandeia_version"):
            versions["pandeia_version_call"] = str(pe.pandeia_version())
    except Exception as e:
        versions["pandeia_version_error"] = f"{type(e).__name__}: {e}"

    t_range0 = time.time()
    wmin, wmax = soSS_order1_range(jdi)
    versions["soss_order1_wmin_um"] = wmin
    versions["soss_order1_wmax_um"] = wmax
    versions["soss_range_s"] = round(time.time() - t_range0, 3)

    snap = pd.read_csv(SNAP, low_memory=False)
    uhi = pd.read_csv(os.path.join(TAB, "etc_uhi_snr.csv"))
    recs = []
    t_all = time.time()
    for name in JWST_TOP10:
        sub = snap[snap.pl_name == name]
        print(f"== {name} ==", flush=True)
        if len(sub) != 1:
            recs.append({"planet": name, "ok": False, "error": f"snapshot rows: {len(sub)}"})
            continue
        try:
            rec, _ = run_one(jdi, u, P, sub.iloc[0], wmin, wmax, native_dir)
        except Exception as e:
            rec = {"planet": name, "ok": False, "error": f"{type(e).__name__}: {e}",
                   "traceback": traceback.format_exc()}
            print(rec["error"], flush=True)
        recs.append(rec)
        print(f"  ok={rec.get('ok')} SNR_ETC={rec.get('SNR_ETC')} err={rec.get('error')}", flush=True)

    versions["runtime_s"] = round(time.time() - t_all, 3)
    etc = pd.DataFrame.from_records(recs)
    merged = uhi.merge(etc, on="planet", how="left", suffixes=("", "_etc"))
    # Keep a compact comparison table for the report.
    cols = [
        "planet", "ntr", "SNR_UHI", "SNR_ETC", "SNR_ETC_white_diag",
        "ok", "error", "sy_jmag", "pl_orbper", "pl_rade", "pl_bmasse",
        "st_rad", "st_teff", "pl_eqt",
    ]
    for c in cols:
        if c not in merged.columns:
            merged[c] = np.nan
    table = merged[cols].copy()
    table["ratio_UHI_over_ETC"] = table["SNR_UHI"] / table["SNR_ETC"]
    table["UHI_ge_5"] = table["SNR_UHI"] >= 5
    table["ETC_ge_5"] = table["SNR_ETC"] >= 5
    table["snr5_agree"] = table["UHI_ge_5"] == table["ETC_ge_5"]

    finite = table["SNR_UHI"].notna() & table["SNR_ETC"].notna() & np.isfinite(table["SNR_UHI"]) & np.isfinite(table["SNR_ETC"])
    all10 = bool(finite.all() and len(table) == 10)
    rho = spearman(table.loc[finite, "SNR_UHI"], table.loc[finite, "SNR_ETC"]) if finite.sum() >= 2 else np.nan
    if all10:
        label = "acuerdo" if rho >= 0.70 else "desacuerdo"
    else:
        label = "sin etiqueta (falta al menos un SNR)"
        rho_for_rule = None
    versions["spearman_rho"] = None if not np.isfinite(rho) else float(rho)
    versions["all_ten_finite"] = all10
    versions["agreement_label"] = label
    if all10 and np.isfinite(table["ratio_UHI_over_ETC"]).any():
        versions["median_ratio_UHI_over_ETC"] = float(np.nanmedian(table["ratio_UHI_over_ETC"]))
        versions["n_snr5_agree"] = int(table["snr5_agree"].sum())

    table.to_csv(os.path.join(TAB, "etc_comparacion.csv"), index=False)
    etc.to_csv(os.path.join(TAB, "etc_pandexo_crudo.csv"), index=False)
    with open(os.path.join(RUNS, "etc_summary.json"), "w") as f:
        json.dump(versions, f, indent=2, default=str)
    print(json.dumps(versions, indent=2, default=str))
    print(table[["planet", "ntr", "SNR_UHI", "SNR_ETC", "ratio_UHI_over_ETC"]].to_string(index=False))
    print("label:", label, "rho:", rho)


if __name__ == "__main__":
    main()
