#!/usr/bin/env python3
"""Fig. 3 options for THM-2 (DRAM product.tsv). A: lollipop chart of module completeness and a checklist of the
detected functions; B: radial bar chart of module completeness and the same checklist.
Usage: python scripts/15_fig3_options.py data/annotation/DRAM_product.tsv <out_dir>"""
import sys, csv, numpy as np
sys.path.insert(0, "scripts")
from thm2_style import *
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, FancyBboxPatch
src, outd = sys.argv[1:3]
h, v = list(csv.reader(open(src), delimiter="\t"))[:2]
num = [(k, float(x)) for k, x in zip(h[1:], v[1:]) if x not in ("True", "False")]
boo = [k for k, x in zip(h[1:], v[1:]) if x == "True"]
CAT = {"energy": GREEN, "carbon": GOLD, "etc": LILAC}
def cat(k):
    if k.startswith("Complex"): return "etc"
    if "Methanogenesis" in k or "Acetyl-CoA pathway" in k or "Wood-Ljungdahl" in k: return "energy"
    return "carbon"
short = {"Acetyl-CoA pathway, CO2 => acetyl-CoA": "Acetyl-CoA pathway, CO$_2$ → acetyl-CoA",
         "Methanogenesis, CO2 => methane": "Methanogenesis, CO$_2$ → CH$_4$",
         "Complex V: V/A-type ATPase, prokaryotes": "V/A-type ATP synthase (complex V)",
         "Complex I: NADH:quinone oxidoreductase, prokaryotes": "NADH:quinone oxidoreductase (complex I)",
         "Glycolysis (Embden-Meyerhof pathway), glucose => pyruvate": "Glycolysis (Embden–Meyerhof), glucose → pyruvate",
         "Reductive citrate cycle (Arnon-Buchanan cycle)": "Reductive citrate cycle (Arnon–Buchanan)",
         "Dicarboxylate-hydroxybutyrate cycle": "Dicarboxylate–hydroxybutyrate cycle",
         "Citrate cycle (TCA cycle, Krebs cycle)": "Citrate cycle (TCA cycle)",
         "Reductive acetyl-CoA pathway (Wood-Ljungdahl pathway)": "Reductive acetyl-CoA pathway (Wood–Ljungdahl)",
         "Reductive pentose phosphate cycle (Calvin cycle)": "Reductive pentose phosphate cycle (Calvin)",
         "Pentose phosphate pathway (Pentose phosphate cycle)": "Pentose phosphate pathway"}
mods = sorted([(k, x) for k, x in num if x > 0], key=lambda t: (t[1], t[0]))
lab = {"Methanogenesis and methanotrophy: Key functional gene": ("Methanogenesis", "Methyl-coenzyme M reductase (mcrA, 2 copies)"),
       "Methanogenesis and methanotrophy: putative but not defining CO2 => methane": ("Methanogenesis", "CO$_2$ → CH$_4$ (supporting genes)"),
       "Methanogenesis and methanotrophy: acetate => methane, pt 1": ("Methanogenesis", "Acetyl-CoA synthetase (acs; acetate → CH$_4$ part 1 only)"),
       "Nitrogen metabolism: nitrogen => ammonia": ("Nitrogen metabolism", "N$_2$ fixation, N$_2$ → NH$_3$ (nifHDK)"),
       "SCFA and alcohol conversions: pyruvate => acetyl CoA v2": ("SCFA and alcohol conversions", "Pyruvate → acetyl-CoA (porABCD)")}
nothing = len(h) - 1 - len(mods) - len(boo)
def checklist(axb):
    axb.axis("off"); axb.set_xlim(0, 1); axb.set_ylim(0, 1)
    axb.text(0.0, 0.98, "Functions detected by DRAM", fontsize=7.5, fontweight="bold", va="top")
    groups = {}
    for k in boo:
        g, t = lab.get(k, (k.split(": ")[0], k.split(": ", 1)[1])); groups.setdefault(g, []).append(t)
    y = 0.88
    for g, items in groups.items():
        hgt = 0.07 + 0.075 * len(items)
        axb.add_patch(FancyBboxPatch((0.0, y - hgt + 0.02), 0.98, hgt, boxstyle="round,pad=0.005,rounding_size=0.02", fc=SAND, ec="none"))
        axb.text(0.03, y - 0.01, g, fontsize=6.8, fontweight="bold", color=GREEN_D, va="center"); y -= 0.075
        for t in items:
            axb.scatter(0.055, y, s=14, marker="o", color=GREEN, zorder=3)
            axb.text(0.1, y, t.replace("Thiosulfate oxidation by SOX complex, thiosulfate => sulfate", "Thiosulfate oxidation by SOX complex"), fontsize=6.3, va="center"); y -= 0.075
        y -= 0.04
    axb.text(0.0, max(y, 0.03), f"Not detected: {nothing} other DRAM modules and functions\n(listed in the DRAM output on Figshare).", fontsize=5.8, color=GREY, va="top")
legend = [Patch(color=CAT["energy"], label="Methanogenesis and C$_1$ fixation"), Patch(color=CAT["carbon"], label="Central carbon metabolism"),
          Patch(color=CAT["etc"], label="ETC complexes")]
# ---- A: lollipop
fig = plt.figure(figsize=(7.2, 3.5))
ax = fig.add_axes([0.33, 0.14, 0.28, 0.8])
for i, (k, x) in enumerate(mods):
    ax.plot([0, 100 * x], [i, i], color=GREY_L, lw=1.4, zorder=1)
    ax.scatter(100 * x, i, s=38, color=CAT[cat(k)], zorder=2, edgecolor="white", lw=0.5)
    ax.text(100 * x + 5, i, f"{100*x:.0f}%", va="center", fontsize=6)
ax.set_yticks(range(len(mods))); ax.set_yticklabels([short.get(k, k) for k, _ in mods], fontsize=6.6)
ax.set_xlim(0, 112); ax.set_xticks([0, 25, 50, 75, 100]); ax.set_ylim(-0.6, len(mods) - 0.4)
ax.set_xlabel("Module completeness (%)", fontsize=7); ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False)
ax.grid(axis="x", color=GREY_L, lw=0.4, ls=":")
ax.legend(handles=legend, fontsize=6, loc="lower right", bbox_to_anchor=(1.12, 0.0))
ax.text(-1.25, 1.0, "a", transform=ax.transAxes, fontsize=9, fontweight="bold")
axb = fig.add_axes([0.66, 0.1, 0.33, 0.86]); checklist(axb); axb.text(-0.04, 1.02, "b", fontsize=9, fontweight="bold")
save(fig, f"{outd}/Fig3_optionA_lollipop_checklist")
# ---- B: segmented bars (each cell = 10% completeness)
fig = plt.figure(figsize=(7.2, 3.5))
ax = fig.add_axes([0.33, 0.14, 0.27, 0.8]); ax.set_xlim(-0.2, 13.5); ax.set_ylim(-0.7, len(mods) - 0.3); ax.axis("off")
for i, (k, x) in enumerate(mods):
    full = x * 10
    for j in range(10):
        f = min(max(full - j, 0), 1)
        ax.add_patch(plt.Rectangle((j, i - 0.32), 0.88, 0.64, color=SAND, lw=0))
        if f > 0: ax.add_patch(plt.Rectangle((j, i - 0.32), 0.88 * f, 0.64, color=CAT[cat(k)], lw=0))
    ax.text(-0.4, i, short.get(k, k), ha="right", va="center", fontsize=6.6)
    ax.text(10.3, i, f"{100*x:.0f}%", va="center", fontsize=6.2)
ax.text(5, -1.1, "Module completeness (each cell, 10%)", ha="center", fontsize=6.6)
ax.legend(handles=legend, fontsize=6, loc="upper center", bbox_to_anchor=(0.2, -0.08), ncol=3)
ax.text(-1.25, 1.0, "a", transform=ax.transAxes, fontsize=9, fontweight="bold")
axb = fig.add_axes([0.66, 0.1, 0.33, 0.86]); checklist(axb); axb.text(-0.04, 1.02, "b", fontsize=9, fontweight="bold")
save(fig, f"{outd}/Fig3_optionB_segmented_checklist")
print("Fig3 ok", len(mods), len(boo))
