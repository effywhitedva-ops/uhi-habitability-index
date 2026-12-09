# Pre-registered IJA analyses (value of information and PandExo)

This folder holds the two analyses added for the International Journal of Astrobiology manuscript of UHI v6.1. They do **not** rescore the published v6.1 lists. The model code and every numerical product under `results/v6.1/` are unchanged from v6.1 / v6.1.1.

Two documents were written and hashed **before** the corresponding runs:

| File | SHA-256 (computed before the run) |
|---|---|
| `PRERREGISTRO_VOI.md` | `ca92dd6f21b273748808c6b6d0339f164fc2957759b4a114efa29e4ff99096bf` |
| `PRERREGISTRO_ETC.md` | `c660ff805050b47a227d395729ef4d6c23fb16b8a3e7ee244e18090162110367` |

Verify them from this directory with `sha256sum -c PRERREGISTRO_VOI.sha256 PRERREGISTRO_ETC.sha256`. The sealed Markdown files are copied byte for byte from the pre-run originals, so they still mention the working-directory paths used when they were written. Those paths are historical. Scripts and result reports in this package use paths relative to the deposit.

Plain-language reports (Spanish) are in `RESULTADOS_VOI.md` and `RESULTADOS_ETC.md`. Shipped tables, figures and run products are under `tablas/`, `figuras/` and `runs/`.

## What the analyses found (summary)

**Value of information (VoI).** 31 measurement–target pairs on the 5σ rocky top tens. A pair is decision-relevant if \(E|\Delta P(\mathrm{top}\,10)|\ge 0.05\) or \(E|\Delta r|\ge 2\) (pre-registered rule, \(N_\mathrm{obs}=200\), measurement seed 43, model seed 42). 18 pairs are relevant, all on the ELT/PCS list: all 10 radii and 8 of 9 masses. No JWST pair is relevant (\(E|\Delta P|\) 0.015–0.027). Ages are not relevant (0.002–0.014). ELT radius \(E|\Delta P|\) ranges from 0.087 (Gl 725 B c) to 0.192 (Wolf 1061 c). The GJ 273 b radius has \(E|\Delta r|=4.94\) and enters or leaves the top 10 in 0.51 of outcomes. The Proxima Cen b mass is not relevant.

**PandExo comparison.** PandExo 2026.7.2 and Pandeia 2026.7, NIRISS SOSS order 1, on the ten 5σ rocky JWST targets. The **pre-registered criterion** is rank agreement: Spearman \(\rho=0.879\ge 0.70\), so the ranks agree. The median ratio \(\mathrm{SNR_{UHI}}/\mathrm{SNR_{ETC}}=0.641\). Gliese 12 b is the largest rank shift (UHI 0.774, 7th; ETC 5.741, 3rd). The count of targets on the same side of \(\mathrm{SNR}\ge 5\) is **5 of 10**. That count is a **diagnostic, not the pre-registered criterion**; it is reported because the pre-registration allowed it as a secondary note, not as the rule that decides agreement.

## Reproduce the value-of-information analysis

Use the same Python 3.13 environment as the rest of this deposit (`requirements.txt` at the package root). Run every command from the package root.

```bash
python3.13 -m venv .venv
.venv/bin/pip install -r requirements.txt
# Optional rule checks (no Monte Carlo):
.venv/bin/python analyses_ija/tests/test_voi_rules.py

# Recapture the official 5σ rocky realisations and the per-target RNG states
# (~3 min). Writes analyses_ija/runs/baseline_*. This step checks identity
# against results/v6.1/uhi_v6_rocky_main_5s.csv.
.venv/bin/python analyses_ija/scripts/capture_baseline.py

# Per-target measurements, seed 43, N_obs = 200. Runtime is tens of minutes.
.venv/bin/python analyses_ija/scripts/voi_run.py

# Figure from the shipped (or regenerated) table:
.venv/bin/python analyses_ija/scripts/make_voi_figure.py
```

To inspect the shipped results without rerunning, open `tablas/voi_por_objetivo.csv` and `runs/voi_summary.json`.

## Reproduce the PandExo / ETC comparison

This comparison uses a **separate** virtual environment. Do not install PandExo into the UHI venv. Software versions (as recorded in `runs/etc_summary.json`):

- `pandexo.engine` 2026.7.2
- `pandeia.engine` 2026.7
- Pandeia instrument data 2026.7 and Pandeia PSFs 2026.7
- Synphot “everything” v16 + Phoenix v3 + Vega CALSPEC `alpha_lyr_stis_011.fits`

Reference data are **not** shipped here (instrument data ~20 MiB, PSFs ~4 GiB, plus Synphot atlases). See `etc_data/README.md` for the official STScI / PandExo download locations and the environment variables `pandeia_refdata`, `PSF_DIR` and `PYSYN_CDBS`. After those variables point at a 2026.7 layout:

```bash
python3.13 -m venv .venv_pandexo
.venv_pandexo/bin/pip install -r analyses_ija/requirements-etc.txt
# or: .venv_pandexo/bin/pip install 'pandexo.engine==2026.7.2'
source analyses_ija/scripts/etc_env.sh   # uses analyses_ija/etc_data/ if present

# UHI-side SNR for the ten JWST targets (uses the UHI code, not PandExo):
.venv/bin/python analyses_ija/scripts/etc_uhi_snr.py

# PandExo run and the Spearman comparison:
.venv_pandexo/bin/python analyses_ija/scripts/etc_compare.py

.venv/bin/python analyses_ija/scripts/make_etc_figure.py
```

The UHI SNR script can use the main UHI venv; the compare script must use the PandExo venv with the three environment variables set. Shipped products: `tablas/etc_comparacion.csv`, `tablas/etc_pandexo_crudo.csv`, `tablas/etc_uhi_snr.csv`, `runs/etc_summary.json`, `figuras/fig_etc.png`.

## Contents of this folder

| Path | What |
|---|---|
| `PRERREGISTRO_VOI.md`, `PRERREGISTRO_ETC.md` | Sealed pre-registrations (read-only copies) and their `.sha256` sidecars |
| `RESULTADOS_VOI.md`, `RESULTADOS_ETC.md` | Written reports of the runs |
| `scripts/` | Commented Python (and `etc_env.sh`) that produced the tables and figures |
| `tests/test_voi_rules.py` | Unit checks of the pre-registered applicability and decision rules |
| `tablas/*.csv` | VoI per-target table, ETC comparison, UHI SNR, raw PandExo rows, baseline facility ranks |
| `figuras/` | `fig_voi` and `fig_etc` as PNG and PDF |
| `runs/` | Summary JSON, logs, captured baseline draws (`.npz`/`.pkl`), per-target PandExo native arrays |
| `etc_data/README.md` | Where to get Pandeia 2026.7 data; the data themselves are not in the deposit |
| `requirements-etc.txt` | Pin for the PandExo / Pandeia venv |

## Licence and AI use

Scripts in this folder are MIT, like the rest of the code in the deposit. Tables, figures and run products are CC BY 4.0. Implementation and execution of these analyses, and the language-editing of the reports under the author's direction, were assisted by Shoggothsito (a custom agent on Grok Bot; the specific underlying model version is not exposed to users). Technical review was assisted by Aetherios (Gemini Neón). The author wrote and hashed the pre-registrations before the runs, reviewed every step, and takes responsibility for the content. See `docs/AI_DISCLOSURE.md` at the package root.
