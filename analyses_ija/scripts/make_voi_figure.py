"""One pre-registered VoI figure: expected absolute shifts by target and measurement."""
import os
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from config import ELT_TOP10, FIG, JWST_TOP10, TAB


def main():
    os.makedirs(FIG, exist_ok=True)
    df = pd.read_csv(os.path.join(TAB, "voi_por_objetivo.csv"))
    colors = {"radius": "#1f4e79", "mass": "#c47b17", "age": "#3b7d4f"}
    labels = {"radius": "Radio", "mass": "Masa verdadera", "age": "Edad estelar"}
    fig, axes = plt.subplots(2, 1, figsize=(9.2, 8.4), sharex=True,
                             gridspec_kw={"height_ratios": [1.15, 2.4]})
    for ax, facility, order, title in (
        (axes[0], "JWST", JWST_TOP10, "JWST (transiting rocky top 10)"),
        (axes[1], "ELT", ELT_TOP10, "ELT/PCS (non-transiting rocky top 10)"),
    ):
        sub = df[df.facility == facility]
        ymap = {p: i for i, p in enumerate(order)}
        # Skip planets with no applicable measurement so the JWST panel is not empty rows only.
        present = [p for p in order if p in set(sub.planet)]
        ymap = {p: i for i, p in enumerate(present)}
        ax.axvline(0.05, color="0.5", ls="--", lw=0.9, zorder=0)
        offsets = {"radius": -0.22, "mass": 0.0, "age": 0.22}
        for kind, off in offsets.items():
            ss = sub[sub.measurement == kind]
            if ss.empty:
                continue
            ys = [ymap[p] + off for p in ss.planet]
            ax.scatter(ss.E_abs_dP, ys, c=colors[kind], s=36, label=labels[kind], zorder=2)
            # Mark decision-relevant points with a ring.
            rel = ss[ss.decision_relevant]
            if not rel.empty:
                ax.scatter([ymap[p] + off for p in rel.planet], rel.E_abs_dP,  # swapped if any
                           facecolors="none", edgecolors="none")  # placeholder
            ax.scatter(ss.loc[ss.decision_relevant, "E_abs_dP"],
                       [ymap[p] + off for p in ss.loc[ss.decision_relevant, "planet"]],
                       facecolors="none", edgecolors="k", s=70, linewidths=0.8, zorder=3)
        ax.set_yticks(range(len(present)))
        ax.set_yticklabels(present)
        ax.invert_yaxis()
        ax.set_title(title, loc="left", fontsize=10)
        ax.set_xlim(0, max(0.25, df.E_abs_dP.max() * 1.08))
        ax.grid(axis="x", ls=":", alpha=0.5)
    axes[1].set_xlabel(r"$E[\,|\Delta P(\mathrm{top}\,10)|\,]$")
    # Single legend
    handles, labs = axes[1].get_legend_handles_labels()
    axes[0].legend(handles[:3], labs[:3], loc="lower right", frameon=False, fontsize=8)
    axes[0].text(0.052, 0.15, "umbral 0.05", fontsize=7, color="0.35", transform=axes[0].get_xaxis_transform())
    fig.suptitle("Valor de la información por objetivo (listas rocosas a 5σ, 200 desenlaces)", fontsize=11)
    fig.tight_layout()
    out = os.path.join(FIG, "fig_voi.png")
    fig.savefig(out, dpi=160)
    fig.savefig(os.path.join(FIG, "fig_voi.pdf"))
    print("wrote", out)


if __name__ == "__main__":
    main()
