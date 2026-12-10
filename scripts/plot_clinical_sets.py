"""Gain of three methods over clinical Cox models built on three clinical variable sets.

Reads results/study2/clinical_sets/cross_set_contrasts.csv and writes figures/clinical_sets.png.
"""
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from figstyle import *  # noqa: E402,F401,F403
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
OUT = REPO / "figures"
OUT.mkdir(exist_ok=True)
SRC = REPO / "results" / "study2" / "clinical_sets" / "cross_set_contrasts.csv"

SETS = ["minimal", "basic", "extended"]
LEVELS = ["Minimal", "Basic", "Extended"]
SUB = ["age, sex", "+ stage", "+ T, N, M, grade,\nMSI, histology,\nsite, radiotherapy"]
METHODS = {"Cox+CPA": "Cox+CPA", "Cox+WSI": "Cox+WSI", "Stacked-Cox": "Stacked Cox"}
STY = {"Cox+CPA": dict(color="#2B2B2B", marker="D", ms=4.2, off=-0.18),
       "Cox+WSI": dict(color=PURPLE, marker="o", ms=4.2, off=0.0),
       "Stacked-Cox": dict(color=GRAY, marker="s", ms=3.8, off=0.18)}


def parse_ci(s):
    lo, hi = re.findall(r"[-+]?\d*\.\d+", s)
    return float(lo), float(hi)


def load():
    d = pd.read_csv(SRC)
    gain, cox = {}, {}
    for r in d.itertuples():
        m = re.match(r"\[(\w+)\] (.+?) - Cox$", r.contrast)
        if m and m.group(2) in METHODS:
            lo, hi = parse_ci(r._6)
            gain[(r.cohort, m.group(2), m.group(1))] = (float(r.dC), lo, hi)
            cox[(r.cohort, m.group(1))] = float(r.C_b)
    return gain, cox


def main():
    gain, cox = load()
    fig, axes = plt.subplots(1, 2, figsize=(173 * MM, 78 * MM), sharey=True)
    fig.subplots_adjust(left=0.115, right=0.99, top=0.84, bottom=0.24, wspace=0.08)
    x = np.arange(3)
    for ax, c, tag, title in zip(axes, ["STAD", "CRC"], ["A", "B"], ["Gastric cancer", "Colorectal cancer"]):
        ax.axvspan(0.5, 1.5, color=BLUE, alpha=0.08, lw=0)
        ax.axhline(0, color=GRAY, lw=0.7, ls="--")
        for m, st in STY.items():
            v = np.array([gain[(c, m, s)] for s in SETS]); xx = x + st["off"]
            ax.plot(xx, v[:, 0], color=st["color"], lw=0.6, alpha=0.5, ls=":")
            ax.errorbar(xx, v[:, 0], yerr=[v[:, 0] - v[:, 1], v[:, 2] - v[:, 0]], fmt=st["marker"], color=st["color"],
                        ms=st["ms"], elinewidth=0.9, capsize=1.6, label=METHODS[m])
        ax.set_xticks(x); ax.set_xticklabels([f"{l}\n{s}" for l, s in zip(LEVELS, SUB)], fontsize=7.2)
        ax.tick_params(axis="x", length=0, pad=3)
        for k, s in enumerate(SETS):
            ax.text(k, -0.062, f"clinical Cox\nC = {cox[(c, s)]:.3f}", ha="center", va="top", fontsize=7, color=BLUE_E)
        ax.set_xlim(-0.5, 2.5); ax.set_ylim(-0.095, 0.16)
        ax.text(1, 0.157, "primary analysis", ha="center", va="top", fontsize=7, color=BLUE_E)
        ax.set_title(title, fontsize=8)
        ax.text(-0.02 if c == "CRC" else -0.15, 1.04, tag, transform=ax.transAxes, fontsize=8, fontweight="bold")
    axes[0].set_ylabel("Difference in pooled C-index from the\nclinical Cox model of the same set")
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h, l, loc="upper center", ncol=3, frameon=False, bbox_to_anchor=(0.54, 1.0),
               handletextpad=0.3, columnspacing=1.6)
    fig.savefig(OUT / "clinical_sets.png", dpi=300)
    print("written", OUT / "clinical_sets.png")


if __name__ == "__main__":
    main()
