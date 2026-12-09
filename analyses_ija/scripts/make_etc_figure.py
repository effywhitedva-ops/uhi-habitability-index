"""One pre-registered ETC figure: SNR_ETC vs SNR_UHI for the JWST rocky top 10."""
import json
import os
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from config import FIG, TAB, RUNS


# Slight manual offsets (axes units) so names do not sit on top of each other.
OFFSET = {
    "TRAPPIST-1 e": (0.15, 0.35),
    "TRAPPIST-1 f": (0.15, -0.15),
    "TRAPPIST-1 d": (0.15, 0.15),
    "TRAPPIST-1 g": (0.15, -0.35),
    "Gliese 12 b": (0.15, 0.15),
    "TOI-1452 b": (0.15, 0.15),
    "Kepler-1649 c": (0.15, -0.20),
    "Kepler-1544 b": (0.20, 0.15),
    "Kepler-442 b": (0.20, -0.25),
    "Kepler-452 b": (0.20, 0.15),
}


def main():
    os.makedirs(FIG, exist_ok=True)
    t = pd.read_csv(os.path.join(TAB, "etc_comparacion.csv"))
    with open(os.path.join(RUNS, "etc_summary.json")) as f:
        s = json.load(f)
    fig, ax = plt.subplots(figsize=(7.2, 6.6))
    xmax = max(8.2, float(t.SNR_UHI.max()) * 1.15, float(t.SNR_ETC.max()) * 1.08)
    ax.plot([0, xmax], [0, xmax], color="0.55", ls="--", lw=1, zorder=0, label="identidad")
    ax.axhline(5, color="0.75", ls=":", lw=0.8, zorder=0)
    ax.axvline(5, color="0.75", ls=":", lw=0.8, zorder=0)
    ax.scatter(t.SNR_UHI, t.SNR_ETC, c="#1f4e79", s=42, zorder=3)
    for _, r in t.iterrows():
        dx, dy = OFFSET.get(r.planet, (0.12, 0.12))
        ax.annotate(r.planet, (r.SNR_UHI, r.SNR_ETC),
                    xytext=(r.SNR_UHI + dx, r.SNR_ETC + dy),
                    fontsize=7.5, color="0.15",
                    arrowprops=dict(arrowstyle="-", color="0.6", lw=0.4))
    ax.set_xlim(0, xmax)
    ax.set_ylim(0, xmax)
    ax.set_xlabel(r"$\mathrm{SNR}_{\mathrm{UHI}}$ (característica de $2H$, punto de la instantánea)")
    ax.set_ylabel(r"$\mathrm{SNR}_{\mathrm{ETC}}$ (PandExo, NIRISS SOSS orden 1)")
    ax.set_title("Comparación prerregistrada del modelo de observabilidad JWST", loc="left", fontsize=11)
    rho = s["spearman_rho"]
    ax.text(0.04, 0.96,
            f"Spearman $\\rho$ = {rho:.3f}\n"
            f"mediana SNR$_\\mathrm{{UHI}}$/SNR$_\\mathrm{{ETC}}$ = {s['median_ratio_UHI_over_ETC']:.3f}\n"
            f"regla: {'acuerdo' if s['agreement_label']=='acuerdo' else s['agreement_label']} ($\\rho\\geq 0.70$, $n=10$)",
            transform=ax.transAxes, va="top", fontsize=8,
            bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="0.8"))
    ax.set_aspect("equal", adjustable="box")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig_etc.png"), dpi=160)
    fig.savefig(os.path.join(FIG, "fig_etc.pdf"))
    print("wrote", os.path.join(FIG, "fig_etc.png"))


if __name__ == "__main__":
    main()
