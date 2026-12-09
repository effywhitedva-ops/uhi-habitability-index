"""Shared paths and the pre-registered target lists (what and why).

The official v6.1.1 tree is imported read-only. Nothing in this folder writes back
to that clone or to any frozen release. Target names are those of the published
5σ rocky JWST and ELT tables (and of demo_ija, which reproduced the same set and order).
"""
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)  # analyses_ija/
# Official v6.1.1 sources and results live at the package root (two levels up
# from this file). They are imported read-only; nothing here writes back to them.
CLONE = os.path.abspath(os.path.join(HERE, "..", ".."))
SNAP = os.path.join(CLONE, "data", "pscomppars_2026-11-18.csv")
SNAP_MD5 = "f2f70b24e67a9054940267e8081c81e8"
OFFICIAL_ROCKY = os.path.join(CLONE, "results", "v6.1", "uhi_v6_rocky_main_5s.csv")

RUNS = os.path.join(ROOT, "runs")
TAB = os.path.join(ROOT, "tablas")
FIG = os.path.join(ROOT, "figuras")

# Published nominal top-10, manuscript order (PRERREGISTRO_VOI.md §3).
JWST_TOP10 = [
    "TRAPPIST-1 e", "Kepler-442 b", "TRAPPIST-1 f", "TRAPPIST-1 d", "TOI-1452 b",
    "Gliese 12 b", "Kepler-452 b", "Kepler-1544 b", "Kepler-1649 c", "TRAPPIST-1 g",
]
ELT_TOP10 = [
    "GJ 273 b", "Wolf 1061 c", "GJ 1061 d", "Proxima Cen b", "GJ 3378 b",
    "Ross 128 b", "GJ 251 b", "GJ 682 b", "GJ 433 d", "Gl 725 B c",
]
ALL_TARGETS = JWST_TOP10 + ELT_TOP10

# Pre-registered analysis knobs (PRERREGISTRO_VOI.md).
N_DRAWS = 10000
SEED_MODEL = 42
SEED_MEAS = 43
N_OBS = 200
THR = 5.0
# Fractional fallbacks already used by official split_normal for measured quantities.
SIG_FRAC = {"radius": 0.10, "mass": 0.20, "age": 0.30}
SIG_FLOOR = {"radius": 0.1, "mass": 0.01, "age": 0.01}
SIG_HI = {"radius": None, "mass": None, "age": 13.8}

# Decision rule (PRERREGISTRO_VOI.md §7).
DP_THRESH = 0.05
DRANK_THRESH = 2.0
