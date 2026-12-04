#!/usr/bin/env python3
"""Fig. 6 options for THM-2 (results/methanogenesis/Methanogenesis_genes_6_genomes_Fig6.tsv).
A: pathway diagram of hydrogenotrophic methanogenesis and energy conservation; each enzyme carries one dot per genome.
B: compact matrix with the six genomes as rows and the genes as columns.
Usage: python scripts/17_fig6_options.py <Fig6 tsv> <out_dir>"""
import sys, csv, numpy as np
sys.path.insert(0, "scripts")
from thm2_style import *
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Circle, Wedge
src, outd = sys.argv[1:3]
R = list(csv.reader(open(src), delimiter="\t")); H = R[0]; rows = R[1:]
GEN = H[3:]
GL = {"sp_THM-2": "THM-2", "sp_KEPCO-1": "KEPCO-1", "sp_KEPCO-2": "KEPCO-2", "marburgensis_Marburg": "Marburg",
      "marburgensis_Clermont": "Clermont", "sp_THM-1": "THM-1"}
cnt = {r[1]: [int(x) for x in r[3:]] for r in rows}
mod = {r[1]: r[0] for r in rows}
def tex(s): return s.replace("H_4", "H$_4$").replace("CO_2", "CO$_2$").replace("N_2", "N$_2$").replace("F_{420}", "F$_{420}$").replace("A_1A_o", "A$_1$A$_o$")
ENZ = {"Fwd": ["fwdA", "fwdB", "fwdC", "fwdD"], "Fmd": ["fmdB", "fmdC"], "Ftr": ["ftr"], "Mch": ["mch"], "Mtd": ["mtd"], "Hmd": ["hmd"],
       "Mer": ["mer"], "Mtr": [f"mtr{x}" for x in "ABCDEFGH"], "Mcr": ["mcrA", "mcrB", "mcrG", "mcrD", "mcrC"],
       "Frh": ["frhA", "frhB", "frhG"], "Mvh": ["mvhA", "mvhG", "mvhD"], "Hdr": ["hdrA", "hdrB", "hdrC"], "Eha": ["ehaO"], "Ehb": ["ehbN"],
       "A$_1$A$_o$ ATP synthase": ["atpA", "atpB"], "Fdh": ["fdhA", "fdhB"], "Nitrogenase": ["nifH", "nifD", "nifK", "nifE", "nifB"]}
def state(e, g):
    v = [cnt[x][g] for x in ENZ[e]]
    return sum(c > 0 for c in v) / len(v), cnt[ENZ[e][0]][g]
def dots(ax, x, y, e, r=0.075, gap=0.19):
    x0 = x - gap * 2.5
    for g in range(6):
        f, c = state(e, g); cx = x0 + g * gap
        ax.add_patch(Circle((cx, y), r, fc="white", ec=GREEN_D, lw=0.6))
        if f >= 1: ax.add_patch(Circle((cx, y), r, fc=BRICK if g == 0 else GREEN, ec=GREEN_D, lw=0.6))
        elif f > 0: ax.add_patch(Wedge((cx, y), r, 90, 90 + 360 * f, fc=GREEN_L, ec=GREEN_D, lw=0.6))
        if c > 1: ax.text(cx, y + r + 0.07, str(c), ha="center", va="bottom", fontsize=5)
def box(ax, x, y, e, w=1.05, h=0.62, sub=None):
    ax.add_patch(FancyBboxPatch((x - w / 2, y - h / 2), w, h, boxstyle="round,pad=0.02,rounding_size=0.08", fc=SAND, ec="none"))
    ax.text(x, y + 0.14, e, ha="center", va="center", fontsize=6.6, fontweight="bold", color=GREEN_D)
    if sub: ax.text(x, y + 0.0, sub, ha="center", va="center", fontsize=4.8, color=GREY, style="italic")
    dots(ax, x, y - 0.17, e)
def arrow(ax, a, b):
    ax.add_patch(FancyArrowPatch(a, b, arrowstyle="-|>", mutation_scale=7, lw=0.8, color=SLATE))
# ---------- A
fig = plt.figure(figsize=(7.2, 5.0)); ax = fig.add_axes([0.01, 0.01, 0.98, 0.98]); ax.set_xlim(0, 10); ax.set_ylim(0, 7); ax.axis("off")
ax.text(0.1, 6.85, "Hydrogenotrophic methanogenesis", fontsize=7.5, fontweight="bold", va="top")
mets1 = [(0.45, 5.9, "CO$_2$"), (3.0, 5.9, "CHO-MFR"), (5.2, 5.9, "CHO-H$_4$MPT"), (7.4, 5.9, "CH≡H$_4$MPT$^+$")]
mets2 = [(7.4, 4.1, "CH$_2$=H$_4$MPT"), (5.2, 4.1, "CH$_3$-H$_4$MPT"), (3.0, 4.1, "CH$_3$-S-CoM"), (0.45, 4.1, "CH$_4$")]
for x, y, t in mets1 + mets2: ax.text(x, y, t, ha="center", va="center", fontsize=6.4, bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=SLATE, lw=0.6))
box(ax, 1.55, 6.35, "Fwd", sub="fwdABCD (W)"); box(ax, 1.55, 5.45, "Fmd", sub="fmdB, fmdC (Mo)")
arrow(ax, (0.8, 5.9), (2.45, 5.9))
box(ax, 4.1, 5.45, "Ftr", sub="ftr"); arrow(ax, (3.55, 5.9), (4.55, 5.9))
box(ax, 6.3, 5.45, "Mch", sub="mch"); arrow(ax, (5.85, 5.9), (6.65, 5.9))
ax.add_patch(FancyArrowPatch((8.2, 5.75), (8.2, 4.25), arrowstyle="-|>", mutation_scale=7, lw=0.8, color=SLATE, connectionstyle="arc3,rad=-0.4"))
box(ax, 9.25, 5.45, "Mtd", sub="mtd, F$_{420}$"); box(ax, 9.25, 4.6, "Hmd", sub="hmd, H$_2$")
box(ax, 6.3, 3.6, "Mer", sub="mer"); arrow(ax, (6.65, 4.1), (5.85, 4.1))
box(ax, 4.1, 3.6, "Mtr", sub="mtrA–H"); arrow(ax, (4.55, 4.1), (3.6, 4.1))
box(ax, 1.55, 3.6, "Mcr", sub="mcrABGDC"); arrow(ax, (2.35, 4.1), (0.8, 4.1))
ax.text(0.1, 2.75, "Hydrogenases, energy conservation, formate and N$_2$ utilization", fontsize=7.5, fontweight="bold", va="top")
for i, e in enumerate(["Frh", "Mvh", "Hdr", "Eha", "Ehb"]):
    box(ax, 0.75 + i * 1.3, 1.95, e, sub=", ".join(ENZ[e]) if len(ENZ[e]) < 4 else None)
box(ax, 7.4, 1.95, "A$_1$A$_o$ ATP synthase", w=1.5, sub="atpA, atpB"); box(ax, 9.15, 1.95, "Fdh", sub="fdhA, fdhB")
box(ax, 1.4, 0.75, "Nitrogenase", w=1.5, sub="nifHDK, nifE, nifB")
lx = 3.2
ax.text(lx, 0.95, "Dots, left to right:", fontsize=6, va="center")
for g, k in enumerate(GEN):
    ax.add_patch(Circle((lx + 1.25 + g * 0.82, 0.95), 0.075, fc=BRICK if g == 0 else GREEN, ec=GREEN_D, lw=0.6))
    ax.text(lx + 1.36 + g * 0.82, 0.95, GL[k], fontsize=5.8, va="center")
ax.add_patch(Circle((lx + 0.1, 0.5), 0.075, fc=GREEN, ec=GREEN_D, lw=0.6)); ax.text(lx + 0.22, 0.5, "all genes found", fontsize=5.8, va="center")
ax.add_patch(Wedge((lx + 1.6, 0.5), 0.075, 90, 90 + 360 * 0.8, fc=GREEN_L, ec=GREEN_D, lw=0.6)); ax.text(lx + 1.72, 0.5, "some genes not found", fontsize=5.8, va="center")
ax.add_patch(Circle((lx + 3.45, 0.5), 0.075, fc="white", ec=GREEN_D, lw=0.6)); ax.text(lx + 3.57, 0.5, "not found", fontsize=5.8, va="center")
ax.text(lx + 4.6, 0.5, "2, two copies of each gene", fontsize=5.8, va="center")
save(fig, f"{outd}/Fig6_optionA_pathway_diagram")
# ---------- B: genomes x genes
genes = [r[1] for r in rows]; mods = []
for r in rows:
    if not mods or mods[-1][0] != r[0]: mods.append([r[0], 0])
    mods[-1][1] += 1
fig = plt.figure(figsize=(7.2, 2.6)); ax = fig.add_axes([0.1, 0.12, 0.89, 0.62])
MC = [GREEN, GOLD, LILAC, SLATE, BRICK]
x0 = 0
for k, (m, n) in enumerate(mods):
    ax.add_patch(plt.Rectangle((x0 - 0.5, -1.25), n, 0.6, color=MC[k % 5], clip_on=False, lw=0))
    SH = {"CO_2 → methyl-H_4MPT": "CO$_2$ → methyl-H$_4$MPT", "Methyl transfer and methane formation": "Methyl transfer, CH$_4$ formation",
          "Hydrogenases and heterodisulfide reductase": "Hydrogenases and Hdr", "ATP synthesis": "ATP", "Formate and N_2 utilization": "Formate, N$_2$"}
    ax.text(x0 - 0.5 + n / 2, -0.95, SH.get(m, tex(m)), ha="center", va="center", fontsize=5.6, color="white", fontweight="bold", clip_on=False)
    if k: ax.axvline(x0 - 0.5, color="white", lw=2)
    x0 += n
for j, g in enumerate(genes):
    for i in range(6):
        c = cnt[g][i]
        ax.add_patch(plt.Rectangle((j - 0.42, i - 0.42), 0.84, 0.84, color=(BRICK if i == 0 else GREEN) if c else "#f1ece0", lw=0))
        if c > 1: ax.text(j, i, str(c), ha="center", va="center", fontsize=5, color="white", fontweight="bold")
ax.set_xlim(-0.6, len(genes) - 0.4); ax.set_ylim(5.6, -1.3)
ax.set_xticks(range(len(genes))); ax.set_xticklabels(genes, rotation=90, fontsize=5.6, style="italic")
ax.set_yticks(range(6)); ax.set_yticklabels([(r"$\it{M.}$ sp. " if k.startswith("sp_") else r"$\it{M.\ marburgensis}$ ") + GL[k] for k in GEN], fontsize=6)
for t in ax.get_yticklabels():
    if "THM-2" in t.get_text(): t.set_color(BRICK); t.set_fontweight("bold")
ax.tick_params(length=0); [ax.spines[s].set_visible(False) for s in ax.spines]
save(fig, f"{outd}/Fig6_optionB_genome_by_gene_matrix")
print("Fig6 ok")
