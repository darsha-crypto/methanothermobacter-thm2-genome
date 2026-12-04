#!/usr/bin/env python3
"""Fig. 8 options for THM-2: read depth of SRA run SRR13558089 on CP043480.1 and BUSCO v5.8.3 completeness.
A: a, circular plot of the depth in 1-kb windows; b, distribution of window depths (box and histogram); c, BUSCO donuts.
B: a, linear depth with a 25-kb rolling median and a marginal histogram (b); c, BUSCO stacked bars.
Usage: python scripts/19_fig8_options.py <depth_1kb.tsv> <stats.json> <busco_short_summary_1.txt> <busco_short_summary_2.txt> <out_dir>"""
import sys, json, re, numpy as np
sys.path.insert(0, "scripts")
from thm2_style import *
import matplotlib.pyplot as plt
dp, st, b1, b2, outd = sys.argv[1:6]
D = [l.rstrip("\n").split("\t") for l in open(dp)][1:]
x = np.array([(float(r[1]) + float(r[2])) / 2 for r in D]); d = np.array([float(r[3]) for r in D]); S = json.load(open(st))
N = S["genome_bp"]; mean = S["mean_depth"]
def busco(p):
    t = open(p).read(); lin = re.search(r"lineage dataset is: (\S+)", t).group(1)
    v = {k: int(re.search(rf"(\d+)\s+{pat}", t).group(1)) for k, pat in (("S", r"Complete and single-copy"), ("D", r"Complete and duplicated"), ("F", r"Fragmented BUSCOs"), ("M", r"Missing BUSCOs"))}
    v["n"] = sum(v.values()); return lin, v
BU = [busco(b1), busco(b2)]
BC = {"S": GREEN, "D": GREEN_D, "F": GOLD, "M": BRICK}
BL = {"S": "Complete, single-copy", "D": "Complete, duplicated", "F": "Fragmented", "M": "Missing"}
roll = np.convolve(d, np.ones(25) / 25, mode="same")
# ---------- A
fig = plt.figure(figsize=(7.2, 3.1))
ax = fig.add_axes([0.0, 0.02, 0.36, 0.92], projection="polar"); ax.set_theta_zero_location("N"); ax.set_theta_direction(-1)
th = 2 * np.pi * x / N
ax.fill_between(th, 0, d, color=GREEN_L, lw=0); ax.plot(th, d, color=GREEN_D, lw=0.4)
ax.plot(np.linspace(0, 2 * np.pi, 300), [mean] * 300, color=BRICK, lw=0.8, ls="--")
ax.set_ylim(0, d.max() * 1.05); ax.set_yticks([250, 500, 750]); ax.set_yticklabels(["250×", "500×", "750×"], fontsize=5.5)
ax.set_xticks(2 * np.pi * np.arange(0, N, 2e5) / N); ax.set_xticklabels([f"{v/1e6:.1f}" for v in np.arange(0, N, 2e5)], fontsize=5.5)
ax.text(0, 0, f"mean\n{mean:.0f}×", ha="center", va="center", fontsize=6.5, color=BRICK, fontweight="bold")
fig.text(0.01, 0.95, "a", fontsize=9, fontweight="bold")
ax = fig.add_axes([0.47, 0.17, 0.19, 0.72])
ax.hist(d, bins=60, color=GREEN, orientation="horizontal"); ax.axhline(mean, color=BRICK, lw=0.8, ls="--")
ax.set_ylabel("Read depth per 1-kb window (×)"); ax.set_xlabel("Windows")
axbx = ax.inset_axes([0.75, 0.0, 0.2, 1.0], sharey=ax); axbx.boxplot(d, widths=0.6, showfliers=True, flierprops=dict(ms=1.5, mec=GREY), medianprops=dict(color=BRICK)); axbx.axis("off")
panel(ax, "b", x=-0.5, y=1.0)
ax = fig.add_axes([0.71, 0.1, 0.28, 0.82]); ax.axis("off"); ax.set_xlim(0, 2); ax.set_ylim(-0.3, 1.25)
for k, (lin, v) in enumerate(BU):
    a = ax.inset_axes([k * 0.5, 0.25, 0.5, 0.6])
    a.pie([v[c] for c in "SDFM"], colors=[BC[c] for c in "SDFM"], startangle=90, counterclock=False, wedgeprops=dict(width=0.35, lw=0))
    a.text(0, 0, f"{100*(v['S']+v['D'])/v['n']:.1f}%", ha="center", va="center", fontsize=7, fontweight="bold")
    a.set_title(lin.replace("_odb10", "") + f"\n{v['n']} markers", fontsize=6)
ax.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=BC[c]) for c in "SDFM"], labels=[BL[c] for c in "SDFM"], fontsize=5.8, loc="lower center", ncol=2, bbox_to_anchor=(1.0, -0.12))
fig.text(0.7, 0.95, "c", fontsize=9, fontweight="bold")
save(fig, f"{outd}/Fig8_optionA_circular_donuts")
# ---------- B
fig = plt.figure(figsize=(7.2, 3.0))
ax = fig.add_axes([0.07, 0.18, 0.5, 0.74])
ax.scatter(x / 1e6, d, s=1.2, color=GREEN_L, lw=0, rasterized=True); ax.plot(x / 1e6, roll, color=GREEN_D, lw=0.8, label="25-kb rolling mean")
ax.axhline(mean, color=BRICK, lw=0.8, ls="--", label=f"Genome mean, {mean:.0f}×"); ax.set_xlim(0, N / 1e6); ax.set_ylim(0, d.max() * 1.05)
ax.set_xlabel("Position on CP043480.1 (Mb)"); ax.set_ylabel("Read depth per 1-kb window (×)"); ax.legend(fontsize=6, loc="lower center", ncol=2)
panel(ax, "a", x=-0.1, y=1.0)
ah = fig.add_axes([0.58, 0.18, 0.08, 0.74], sharey=ax); ah.hist(d, bins=60, color=SLATE, orientation="horizontal"); ah.tick_params(axis="y", labelleft=False); ah.set_xlabel("Windows")
panel(ah, "b", x=-0.05, y=1.0)
ab = fig.add_axes([0.76, 0.3, 0.22, 0.5])
for k, (lin, v) in enumerate(BU):
    left = 0
    for c in "SDFM":
        w = 100 * v[c] / v["n"]; ab.barh(k, w, left=left, color=BC[c], height=0.55); left += w
    ab.text(101, k, f"{100*(v['S']+v['D'])/v['n']:.1f}%", va="center", fontsize=6)
ab.set_yticks([0, 1]); ab.set_yticklabels([f"{l.replace('_odb10','')}\n({v['n']})" for l, v in BU], fontsize=6); ab.set_xlim(0, 100); ab.set_xlabel("BUSCO markers (%)")
ab.invert_yaxis(); ab.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=BC[c]) for c in "SDFM"], labels=[BL[c] for c in "SDFM"], fontsize=5.6, loc="upper center", bbox_to_anchor=(0.4, -0.35), ncol=2)
panel(ab, "c", x=-0.6, y=1.25)
save(fig, f"{outd}/Fig8_optionB_linear_marginal_bars")
print("Fig8 ok", BU)
