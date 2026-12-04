#!/usr/bin/env python3
"""Fig. 5 options for THM-2 (values written by scripts/02_make_pangenome_figures.py).
A: a, accumulation curves with 95% intervals as error bars; b, COG categories as a bubble matrix.
B: a, gene-family frequency spectrum (families present in k of the six genomes); b, COG categories as a dot plot.
Usage: python scripts/16_fig5_options.py <dir with Fig5a_accumulation_values.tsv and Fig5_COG_categories_values.tsv> <out_dir>"""
import sys, csv, numpy as np
sys.path.insert(0, "scripts")
from thm2_style import *
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
vd, outd = sys.argv[1:3]
acc = [l.rstrip("\n").split("\t") for l in open(f"{vd}/Fig5a_accumulation_values.tsv") if not l.startswith("#")]
gamma = float([l for l in open(f"{vd}/Fig5a_accumulation_values.tsv") if l.startswith("#")][0].split("=")[-1])
acc = np.array([[float(x) for x in r] for r in acc[1:]])
cogr = list(csv.reader(open(f"{vd}/Fig5_COG_categories_values.tsv"), delimiter="\t"))[1:]
cog = [(r[0], r[1], float(r[2]), float(r[3]), float(r[4])) for r in cogr if max(map(float, r[2:5])) > 0]
cog = [c for c in cog if max(c[2:]) >= 0.5]
CL = [("core", GREEN), ("accessory", GOLD), ("genome-specific", BRICK)]
P = [l.rstrip("\n").split("\t") for l in open("results/pangenome/Pangenome_presence_absence_matrix.tsv")]
k = [sum(float(x) > 0 for x in r[2:]) for r in P[1:]]; G = len(P[0]) - 2
spec = [k.count(i) for i in range(1, G + 1)]
def accplot(ax):
    n = acc[:, 0]
    for j, (lab, col, mk) in enumerate((("Pangenome", GREEN_D, "s"), ("Core genome", GOLD, "o"))):
        med, lo, hi = acc[:, 1 + 3 * j], acc[:, 2 + 3 * j], acc[:, 3 + 3 * j]
        ax.errorbar(n, med, yerr=[med - lo, hi - med], color=col, marker=mk, ms=3.5, lw=1.1, capsize=2, elinewidth=0.7, label=lab)
    ax.set_xlabel("Number of genomes"); ax.set_ylabel("Gene families"); ax.set_xticks(n)
    ax.text(0.03, 0.97, f"Heaps' law γ = {gamma:.2f}", transform=ax.transAxes, va="top", fontsize=6.3)
    ax.legend(fontsize=6, loc="center right")
cats = [c[0] for c in cog]
# ---------- A
fig = plt.figure(figsize=(7.2, 3.9))
ax = fig.add_axes([0.07, 0.14, 0.27, 0.78]); accplot(ax); panel(ax, "a", x=-0.22, y=1.0)
axb = fig.add_axes([0.66, 0.06, 0.33, 0.9])
for j, (lab, col) in enumerate(CL):
    for i, c in enumerate(cog):
        v = c[2 + j]
        if v > 0: axb.scatter(j, i, s=v * 22, color=col, alpha=0.85, lw=0)
        axb.text(j + 0.28, i, f"{v:.1f}" if v else "–", va="center", fontsize=5.2, color=GREY)
axb.set_yticks(range(len(cog))); axb.set_yticklabels([f"{c[0]}  {c[1]}" for c in cog], fontsize=5.6)
axb.set_xticks(range(3)); axb.set_xticklabels([c[0] for c in CL], fontsize=6.5); axb.xaxis.tick_top()
axb.set_xlim(-0.5, 2.7); axb.set_ylim(len(cog) - 0.5, -0.8); [axb.spines[s].set_visible(False) for s in axb.spines]; axb.tick_params(length=0)
for i in range(0, len(cog), 2): axb.axhspan(i - 0.5, i + 0.5, color="#f7f3ea", zorder=0)
for v in (5, 10):
    axb.scatter([], [], s=v * 22, color=GREY, label=f"{v}%")
axb.legend(fontsize=5.8, loc="lower right", bbox_to_anchor=(1.05, -0.07), ncol=2, title="Share of COG-annotated families", title_fontsize=5.6)
panel(axb, "b", x=-0.95, y=1.0)
save(fig, f"{outd}/Fig5_optionA_errorbars_bubbles")
# ---------- B
fig = plt.figure(figsize=(7.2, 3.9))
ax = fig.add_axes([0.07, 0.14, 0.27, 0.78])
cols = [BRICK] + [GOLD] * (G - 2) + [GREEN]
ax.bar(range(1, G + 1), spec, color=cols, width=0.7)
for i, v in enumerate(spec): ax.text(i + 1, v + 15, f"{v:,}", ha="center", fontsize=6)
ax.set_xlabel("Number of genomes containing the family"); ax.set_ylabel("Gene families"); ax.set_xticks(range(1, G + 1))
ax.text(0.03, 0.97, f"{sum(spec):,} families\nHeaps' law γ = {gamma:.2f}", transform=ax.transAxes, va="top", fontsize=6.3)
ax.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=c) for _, c in CL], labels=[c for c, _ in CL], fontsize=6, loc="center left", bbox_to_anchor=(0.0, 0.62))
panel(ax, "a", x=-0.22, y=1.0)
axb = fig.add_axes([0.66, 0.12, 0.33, 0.84])
for i, c in enumerate(cog):
    vals = c[2:]; axb.plot([min(vals), max(vals)], [i, i], color=GREY_L, lw=1.2, zorder=1)
    for j, (lab, col) in enumerate(CL):
        axb.scatter(vals[j], i, s=18, color=col, zorder=2, edgecolor="white", lw=0.4)
axb.set_yticks(range(len(cog))); axb.set_yticklabels([f"{c[0]}  {c[1]}" for c in cog], fontsize=5.6)
axb.set_ylim(len(cog) - 0.5, -0.5); axb.set_xlabel("COG-annotated families of each class (%)"); axb.tick_params(axis="y", length=0)
axb.grid(axis="x", color=GREY_L, lw=0.4, ls=":"); axb.spines["left"].set_visible(False)
axb.legend(handles=[Line2D([], [], marker="o", ls="", color=c, label=l) for l, c in CL], fontsize=6, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3)
panel(axb, "b", x=-0.95, y=1.0)
save(fig, f"{outd}/Fig5_optionB_spectrum_dotplot")
print("Fig5 ok", spec, gamma, len(cog))
