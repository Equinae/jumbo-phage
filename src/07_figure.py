#!/usr/bin/env python3
"""07c_figure.py
The main figure: distance between a phage and its host against genome size, for both outcomes.
Reads:  data/processed/phage_features.csv
Writes: results/fig_size_vs_distance.png   (7.2 inches wide, 400 dpi)
Run from the project folder:  python src/07c_figure.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
d = pd.read_csv(ROOT / "data" / "processed" / "phage_features.csv")
d = d[d["host_tier"] == 1].reset_index(drop=True)
d["jumbo"] = d["jumbo"].astype(int)
d["kb"] = d["length"] / 1000

GREY, BLUE, BLACK = "#8C8C8C", "#0072B2", "#111111"
plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 8,
                     "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.spines.top": False, "axes.spines.right": False,
                     "xtick.direction": "out", "ytick.direction": "out", "savefig.dpi": 400, "legend.frameon": False})

edges = [0, 50, 100, 150, 200, 300, np.inf]                       # size classes in kb, for the medians
labels_x = [25, 75, 125, 175, 250, 400]                           # where each class's marker sits on the x axis (kb)
d["bin"] = pd.cut(d["kb"], edges, right=False, labels=False)
nj, nn = int(d["jumbo"].sum()), int((d["jumbo"] == 0).sum())

fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.1), layout="constrained")
panels = [("gc_dist_pp", "GC difference from host\n(percentage points)"),
          ("js4_dist", "4-letter word distance\nfrom host (0 to 1)")]
for ax, (y, ylab) in zip(axes, panels):
    for flag, color, size, alpha, z in ((0, GREY, 5, 0.35, 1), (1, BLUE, 9, 0.65, 2)):
        s = d[d["jumbo"] == flag]
        ax.scatter(s["kb"], s[y], s=size, color=color, alpha=alpha, linewidths=0, zorder=z, rasterized=True)
    g = d.groupby("bin")[y]
    med, q1, q3 = g.median(), g.quantile(0.25), g.quantile(0.75)
    xs = np.array([labels_x[int(i)] for i in med.index])
    ax.errorbar(xs, med.values, yerr=[med.values - q1.values, q3.values - med.values], fmt="D", color=BLACK, ms=4.5,
                capsize=2, lw=1, zorder=4)
    ax.plot(xs, med.values, color=BLACK, lw=1, zorder=3)
    ax.axvline(200, color=BLACK, lw=0.8, ls=(0, (4, 3)), zorder=0)
    ax.set_xscale("log")
    ax.set_xticks([20, 50, 100, 200, 500])
    ax.set_xticklabels(["20", "50", "100", "200", "500"])
    ax.set_xlim(14, 800)
    ax.set_ylim(bottom=0)
    ax.set_xlabel("Genome size (kb)")
    ax.set_ylabel(ylab)
    ax.minorticks_off()
fig.suptitle("Composition distance between a phage and its host, by genome size", ha="center", fontsize=9)
handles = [plt.Line2D([], [], marker="o", ls="", color=GREY, ms=4, label=f"Non-jumbo phage (n = {nn:,})"),
           plt.Line2D([], [], marker="o", ls="", color=BLUE, ms=5, label=f"Jumbo phage, 200 kb or more (n = {nj:,})"),
           plt.Line2D([], [], marker="D", ls="-", color=BLACK, ms=4.5, label="Median and middle half of each size class"),
           plt.Line2D([], [], color=BLACK, lw=0.8, ls=(0, (4, 3)), label="200 kb")]
fig.legend(handles=handles, loc="outside lower center", ncols=2, handletextpad=0.4, columnspacing=1.5)
out = ROOT / "results" / "fig_size_vs_distance.png"
out.parent.mkdir(exist_ok=True)
fig.savefig(out)
print(f"saved {out}   (phages: {len(d)}, jumbo: {nj})")