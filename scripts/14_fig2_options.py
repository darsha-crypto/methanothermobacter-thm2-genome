#!/usr/bin/env python3
"""Fig. 2 options for THM-2 (same tree and ANI data as scripts/04_draw_species_tree.py).
A: rectangular tree with a scale bar and an aligned lollipop column of ANI to THM-2, b: ANI matrix as a bubble grid.
B: radial tree, b: lower-triangle ANI heat map.
Usage: python scripts/14_fig2_options.py <out_dir>"""
import io, re, sys, math, numpy as np
sys.path.insert(0, "scripts")
from thm2_style import *
import matplotlib.pyplot as plt
from Bio import Phylo
class A_: tree = "data/kbase_reports/SpeciesTree_THM2_labels.newick"; ani = "results/ani/FastANI_matrix_mean_reciprocal.tsv"
a = A_(); outd = sys.argv[1]
# KBase label -> (italic part, plain part, is user genome)
NAMES = {
    "194524/101/1": ("Methanothermobacter", "sp. THM-2 (this study)"),
    "194524/102/1": ("Methanothermobacter", "sp. KEPCO-1"),
    "194524/4/1": ("Methanothermobacter", "sp. KEPCO-2"),
    "194524/129/1": ("Methanothermobacter", "sp. THM-1"),
    "194524/105/1": ("Methanothermobacter marburgensis", "Marburg"),
    "194524/267/1": ("Methanothermobacter marburgensis", "Clermont"),
}
FOCAL = "194524/101/1"

def pretty(label):
    m = re.search(r"User Genome (\d+/\d+/\d+)", label)
    if m:
        it, pl = NAMES[m.group(1)]; return it, pl, True, m.group(1) == FOCAL
    m = re.match(r"(.+?) \[GCF (\d+\.\d)\]", label)
    name, acc = m.group(1), "GCF_" + m.group(2)
    parts = name.split(" ")
    if len(parts) >= 2 and parts[1] == "sp.":
        it, pl = parts[0], " ".join(parts[1:])
    else:
        it, pl = " ".join(parts[:2]), " ".join(parts[2:])
    return it, (pl + " " if pl else "") + acc, False, False

raw = open(a.tree).read().strip()
# protect labels containing spaces/brackets so Bio.Phylo can parse them
labels = re.findall(r"[(,]([^(),:]+?\[[^\]]+\]):", raw)
tmp = raw
for i, l in enumerate(labels):
    tmp = tmp.replace(l + ":", f"T{i}:", 1)
tree = Phylo.read(io.StringIO(tmp), "newick")
lab = {f"T{i}": pretty(l) for i, l in enumerate(labels)}
# the KBase reference copy of M. marburgensis str. Marburg (GCF_000145295.1) duplicates the pangenome genome
# (branch length ~0); prune it so each genome appears once
for c in list(tree.get_terminals()):
    if "GCF_000145295.1" in lab[c.name][1]:
        tree.prune(c)
outg = [c for c in tree.get_terminals() if lab[c.name][0].startswith("Methanobacterium")]
tree.root_with_outgroup(tree.common_ancestor(outg))
tree.ladderize(reverse=True)


tips = tree.get_terminals(); ys = {c: i for i, c in enumerate(tips)}
def ny(cl): return ys[cl] if cl.is_terminal() else (ny(cl.clades[0]) + ny(cl.clades[-1])) / 2
xmax = max(tree.distance(c) for c in tips)
rows = [l.rstrip("\n").split("\t") for l in open(a.ani)]
names = rows[0][1:]; ANI = np.array([[float(x) for x in r[1:]] for r in rows[1:]])
def key(n): return n.replace("Methanothermobacter ", "")
ani_thm2 = {key(n): ANI[0, j] for j, n in enumerate(names)}
def tipkey(c):
    it, pl, user, foc = lab[c.name]
    if not user: return None
    return (it.replace("Methanothermobacter", "").strip() + " " + pl.replace(" (this study)", "")).strip()
def tiplabel(c):
    it, pl, user, foc = lab[c.name]
    return r"$\it{" + it.replace(" ", r"\ ") + "}$ " + pl.replace("Delta H", "ΔH")
def tipcol(c):
    it, pl, user, foc = lab[c.name]
    return BRICK if foc else ("black" if it.startswith("Methanothermobacter") else GREY)
def draw_rect(ax, x0=0.0):
    for cl in tree.find_clades(order="preorder"):
        x = tree.distance(cl); y = ny(cl)
        if not cl.is_terminal():
            ax.plot([x, x], [ny(cl.clades[0]), ny(cl.clades[-1])], color=GREEN_D, lw=0.8)
            for ch in cl.clades:
                ax.plot([x, tree.distance(ch)], [ny(ch)] * 2, color=GREEN_D, lw=0.8)
            if cl.confidence is not None and cl.confidence >= 0.9 and cl != tree.root:
                ax.plot(x, y, "o", ms=2.6, color=GREEN_D, mec="white", mew=0.3)
    for c in tips:
        ax.text(tree.distance(c) + xmax * 0.015, ys[c], tiplabel(c), va="center", fontsize=6.4, color=tipcol(c),
                fontweight="bold" if lab[c.name][3] else "normal")
# ---------------- Option A
fig = plt.figure(figsize=(7.2, 6.6))
ax = fig.add_axes([0.02, 0.42, 0.66, 0.56]); draw_rect(ax)
ax.set_xlim(-xmax * 0.02, xmax * 1.75); ax.set_ylim(len(tips) - 0.4, -0.8); ax.set_axis_off()
sb = 0.1 if xmax > 0.4 else 0.05
ax.plot([0, sb], [len(tips) - 0.6] * 2, color="k", lw=0.8); ax.text(sb / 2, len(tips) - 0.85, f"{sb}", ha="center", fontsize=6)
ax.plot([], [], "o", color=GREEN_D, ms=3, label="Local support ≥ 0.9"); ax.legend(loc="lower right", fontsize=6)
panel(ax, "a", x=-0.01, y=0.98)
al = fig.add_axes([0.74, 0.42, 0.22, 0.56], sharey=ax)
for c in tips:
    k = tipkey(c)
    if k is None: continue
    v = ani_thm2[k]
    al.plot([80, v], [ys[c]] * 2, color=GREY_L, lw=1.2, zorder=1)
    al.plot(v, ys[c], "o", ms=5, color=BRICK if lab[c.name][3] else (GREEN if v >= 95 else SLATE), zorder=2)
    al.text(v + (0.8 if v < 99 else -0.8), ys[c], "" if lab[c.name][3] else f"{v:.2f}", fontsize=5.5, ha="left" if v < 99 else "right", va="center")
al.axvline(95, color=GOLD, lw=0.8, ls="--"); al.text(95.2, -0.6, "95%", fontsize=5.5, color=GOLD)
al.set_xlim(80, 101); al.set_xlabel("ANI to THM-2 (%)", fontsize=6.5); al.tick_params(axis="y", left=False, labelleft=False)
al.spines["left"].set_visible(False); al.tick_params(labelsize=6)
# b: bubble grid
order = ["marburgensis Marburg", "sp. THM-2", "sp. KEPCO-1", "marburgensis Clermont", "sp. KEPCO-2", "sp. THM-1"]
idx = [next(i for i, n in enumerate(names) if n.endswith(o)) for o in order]
M = ANI[np.ix_(idx, idx)]
labs = [(r"$\it{M.}$ sp. " + o.split(" ", 1)[1]) if o.startswith("sp.") else (r"$\it{M.\ marburgensis}$ " + o.split(" ", 1)[1]) for o in order]
axb = fig.add_axes([0.2, 0.05, 0.38, 0.3])
for i in range(6):
    for j in range(6):
        if i == j: continue
        v = M[i, j]
        axb.scatter(j, i, s=(v - 79) ** 1.8 * 2.2, color=GREEN if v >= 95 else SLATE, alpha=0.9, lw=0)
        axb.text(j, i, f"{v:.1f}", ha="center", va="center", fontsize=5, color="white" if v >= 90 else "black")
axb.set_xticks(range(6)); axb.set_xticklabels(labs, rotation=50, ha="right", fontsize=6); axb.set_yticks(range(6)); axb.set_yticklabels(labs, fontsize=6)
axb.set_xlim(-0.6, 5.6); axb.set_ylim(5.6, -0.6); axb.set_aspect("equal")
for t in axb.get_xticklabels() + axb.get_yticklabels():
    if "THM-2" in t.get_text(): t.set_color(BRICK)
for s_ in axb.spines.values(): s_.set_visible(False)
axb.tick_params(length=0)
lg = fig.add_axes([0.62, 0.12, 0.3, 0.18]); lg.set_axis_off(); lg.set_xlim(0, 1); lg.set_ylim(0, 1)
for k, (v, col) in enumerate(((97, GREEN), (95, GREEN), (82, SLATE))):
    lg.scatter(0.1, 0.8 - k * 0.3, s=(v - 79) ** 1.8 * 2.2, color=col, lw=0); lg.text(0.25, 0.8 - k * 0.3, f"{v}% ANI", va="center", fontsize=6)
lg.text(0, 1.05, "Bubble area scales with ANI;\ngreen, at least 95%", fontsize=6, va="bottom")
panel(axb, "b", x=-0.75, y=1.02)
save(fig, f"{outd}/Fig2_optionA_tree_ANI_lollipop")
# ---------------- Option B: tree with the >=95% ANI clade shaded + triangular heat map
fig = plt.figure(figsize=(7.2, 6.4))
ax = fig.add_axes([0.01, 0.43, 0.97, 0.55])
clade = tree.common_ancestor([c for c in tips if lab[c.name][2] and "THM-1" not in lab[c.name][1]])
ylo = min(ys[c] for c in clade.get_terminals()) - 0.45; yhi = max(ys[c] for c in clade.get_terminals()) + 0.45
ax.add_patch(plt.Rectangle((tree.distance(clade) - xmax * 0.01, ylo), xmax * 2.1, yhi - ylo, color=GREEN_L, alpha=0.35, lw=0))
ax.text(xmax * 1.95, (ylo + yhi) / 2, "≥95% ANI\nto THM-2", fontsize=5.8, color=GREEN_D, ha="right", va="center")
draw_rect(ax); ax.set_xlim(-xmax * 0.02, xmax * 2.0); ax.set_ylim(len(tips) - 0.3, -0.7); ax.set_axis_off()
ax.plot([0, sb], [len(tips) - 0.5] * 2, color="k", lw=0.8); ax.text(sb / 2, len(tips) - 0.75, f"{sb}", ha="center", fontsize=6)
ax.plot([], [], "o", color=GREEN_D, ms=3, label="Local support ≥ 0.9"); ax.legend(loc="lower right", fontsize=6)
panel(ax, "a", x=0.0, y=0.98)
axb = fig.add_axes([0.3, 0.06, 0.34, 0.3])
from matplotlib.colors import LinearSegmentedColormap
cm = LinearSegmentedColormap.from_list("g", ["#f4f1e8", GREEN_L, GREEN, GREEN_D])
L = np.where(np.tril(np.ones_like(M), -1) > 0, M, np.nan)
im = axb.imshow(L, cmap=cm, vmin=80, vmax=100)
for i in range(6):
    for j in range(i):
        axb.text(j, i, f"{M[i,j]:.1f}", ha="center", va="center", fontsize=5.4, color="white" if M[i, j] >= 95 else "black")
axb.set_xticks(range(6)); axb.set_xticklabels(labs, rotation=50, ha="right", fontsize=5.8); axb.set_yticks(range(6)); axb.set_yticklabels(labs, fontsize=5.8)
for t in axb.get_xticklabels() + axb.get_yticklabels():
    if "THM-2" in t.get_text(): t.set_color(BRICK)
for s_ in axb.spines.values(): s_.set_visible(False)
axb.tick_params(length=0)
cb = fig.colorbar(im, ax=axb, fraction=0.04, pad=0.02); cb.set_label("ANI (%)", fontsize=6); cb.ax.tick_params(labelsize=5.5)
panel(axb, "b", x=-0.75, y=1.02)
save(fig, f"{outd}/Fig2_optionB_tree_clade_triangle")
print("Fig2 ok", len(tips))
