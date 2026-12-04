#!/usr/bin/env python3
"""Fig. 1 options for THM-2. A: linear two-row genome map; B: circular map with CDSs coloured by COG category
and the cumulative GC skew.
Usage: python scripts/13_fig1_options.py <assembly.fasta> <prokka.gff> <COGs-Prokka.csv> <out_dir>"""
import sys, csv, json, collections, numpy as np
sys.path.insert(0, "scripts")
from thm2_style import *
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch
from matplotlib.lines import Line2D
fa, gff, cogcsv, outd = sys.argv[1:5]
seq = "".join(l.strip() for l in open(fa) if not l.startswith(">")).upper(); N = len(seq)
genes, cdsids, feats = {}, set(), []
for l in open(gff):
    if l.startswith("#") or "\t" not in l: continue
    c = l.rstrip("\n").split("\t")
    if len(c) < 9: continue
    a = dict(x.strip().split("=", 1) for x in c[8].split(";") if "=" in x)
    if c[2] == "gene": genes[a["ID"]] = (int(c[3]), int(c[4]), c[6], a.get("product", ""))
    elif c[2] == "CDS": cdsids.add(a["ID"].replace("_CDS", ""))
for gid, (s, e, st, prod) in genes.items():
    t = "CDS" if gid in cdsids else ("rRNA" if "ribosomal RNA" in prod else "tRNA")
    feats.append((t, s, e, st, gid, prod))
# COG per gene: best bit score
best = {}
for r in csv.DictReader(open(cogcsv)):
    g, s = r["Feature"], float(r["Bit Score"])
    if g not in best or s > best[g][1]: best[g] = (r["Domain Accession"], s)
cog2cat = json.load(open("data/cog2cat.json"))
cats = {l.split("\t")[0]: ("#" + l.split("\t")[1], l.rstrip("\n").split("\t")[2]) for l in open("data/cog_functional_categories.tab")}
def cat_of(g):
    c = cog2cat.get(best.get(g, ("", 0))[0], "")
    return c[0] if c else None
# windows
W, STEP = 5000, 1000
pos = np.arange(0, N, STEP); gc = []; sk = []
for p in pos:
    s = seq[p:p + W] if p + W <= N else seq[p:] + seq[:p + W - N]
    g, c = s.count("G"), s.count("C"); gc.append((g + c) / len(s) * 100); sk.append((g - c) / max(g + c, 1))
gc, sk = np.array(gc), np.array(sk); mean_gc = (seq.count("G") + seq.count("C")) / N * 100
# cumulative skew per 1 kb
cum = np.cumsum([(seq[p:p+STEP].count("G") - seq[p:p+STEP].count("C")) / max(seq[p:p+STEP].count("G") + seq[p:p+STEP].count("C"), 1) for p in pos])
ncds = sum(f[0] == "CDS" for f in feats); ntr = sum(f[0] == "tRNA" for f in feats); nrr = sum(f[0] == "rRNA" for f in feats)

# ---------- Option A: linear two-row map
fig = plt.figure(figsize=(7.2, 4.6))
H = N / 2; rows = [(0, H), (H, N)]
gs = fig.add_gridspec(7, 1, height_ratios=[1.5, .7, .7, .35, 1.5, .7, .7], hspace=0.08)
for r, (x0, x1) in enumerate(rows):
    o = 4 * r
    ag, ac, ak = fig.add_subplot(gs[o]), fig.add_subplot(gs[o + 1]), fig.add_subplot(gs[o + 2])
    for ax in (ag, ac, ak):
        ax.set_xlim(x0, x1)
        for s in ("top", "right"): ax.spines[s].set_visible(False)
    ag.axhline(0, color=GREY, lw=0.5)
    for t, s, e, st, gid, prod in feats:
        if e < x0 or s > x1: continue
        if t == "CDS":
            y = 0.08 if st == "+" else -0.92
            ag.add_patch(Rectangle((s, y), e - s, 0.84, color=GREEN if st == "+" else SLATE, lw=0))
        elif t == "tRNA":
            ag.plot([s, s], [-1.05, 1.05], color=GOLD, lw=0.7)
        elif t == "rRNA":
            ag.plot([s], [1.35], marker="v", color=BRICK, ms=4)
    ag.set_ylim(-1.2, 1.6); ag.set_yticks([0.5, -0.5]); ag.set_yticklabels(["CDS +", "CDS −"])
    ag.tick_params(axis="x", labelbottom=False, length=0); ag.spines["bottom"].set_visible(False)
    m = (pos >= x0) & (pos <= x1)
    ac.plot(pos[m], gc[m], color=GREEN_D, lw=0.6); ac.axhline(mean_gc, color=GREY, lw=0.5, ls="--")
    ac.set_ylabel("GC (%)", fontsize=6.5); ac.tick_params(axis="x", labelbottom=False)
    ak.fill_between(pos[m], 0, sk[m], where=sk[m] >= 0, color=GOLD, lw=0)
    ak.fill_between(pos[m], 0, sk[m], where=sk[m] < 0, color=LILAC, lw=0)
    ak.set_ylabel("GC skew", fontsize=6.5); ak.set_ylim(-0.15, 0.15)
    ak.set_xticks(np.arange(np.ceil(x0 / 1e5) * 1e5, x1 + 1, 1e5))
    ak.set_xticklabels([f"{v/1e6:.1f}" for v in ak.get_xticks()]); ak.set_xlabel("Position (Mb)" if r else "")
fig.legend(handles=[Patch(color=GREEN, label="CDS, forward strand"), Patch(color=SLATE, label="CDS, reverse strand"),
    Line2D([], [], color=GOLD, lw=1, label="tRNA gene"), Line2D([], [], color=BRICK, marker="v", ls="", ms=4, label="rRNA gene"),
    Patch(color=GOLD, label="GC skew +"), Patch(color=LILAC, label="GC skew −")], loc="lower center", ncol=6, fontsize=6,
    bbox_to_anchor=(0.5, -0.04))
fig.text(0.125, 0.905, f"THM-2 chromosome  ·  {N:,} bp  ·  GC {mean_gc:.2f}%  ·  {ncds:,} CDS  ·  {ntr} tRNA  ·  {nrr} rRNA genes",
         fontsize=7, ha="left")
save(fig, f"{outd}/Fig1_optionA_linear_map")

# ---------- Option B: circular, CDS coloured by COG super-group
GROUPS = [("Information storage and processing", "JAKLB", GREEN), ("Cellular processes and signalling", "DYVTMNZWUOX", GOLD),
          ("Metabolism", "CGEFHIPQ", LILAC), ("Poorly characterized", "RS", SLATE)]
def grp(c):
    for i, (n, letters, col) in enumerate(GROUPS):
        if c and c in letters: return i
    return None
fig = plt.figure(figsize=(7.2, 4.6)); ax = fig.add_axes([0.02, 0.02, 0.6, 0.96], projection="polar")
ax.set_theta_zero_location("N"); ax.set_theta_direction(-1); ax.set_axis_off(); ax.set_ylim(0, 10.6)
th = lambda x: 2 * np.pi * x / N
used = collections.Counter()
for t, s0, e, st, gid, prod in feats:
    if t == "CDS":
        g = grp(cat_of(gid)); used[g] += 1
        ax.bar(th((s0 + e) / 2), 0.95, width=max(th(e - s0), 0.0015), bottom=8.65 if st == "+" else 7.6,
               color=GROUPS[g][2] if g is not None else GREY_L, lw=0)
    else:
        ax.bar(th(s0), 0.7, width=0.006, bottom=6.75, color=BRICK if t == "rRNA" else "#3b3b3b", lw=0)
ax.bar(th(pos), (gc - mean_gc) / 12, width=th(STEP), bottom=5.6, color=np.where(gc >= mean_gc, GREEN_D, GREY), lw=0)
cn = (cum - cum.min()) / (cum.max() - cum.min())
ax.plot(th(pos), 2.3 + 2.3 * cn, color=BRICK, lw=0.9)
ax.plot(np.linspace(0, 2 * np.pi, 400), [9.8] * 400, color="k", lw=0.6)
for v in range(0, N, 200000):
    ax.plot([th(v)] * 2, [9.8, 10.05], color="k", lw=0.6)
    ax.text(th(v), 10.4, f"{v/1e6:.1f} Mb" if v == 0 else f"{v/1e6:.1f}", ha="center", va="center", fontsize=6)
ax.text(0, 0, f"THM-2\n{N:,} bp\nGC {mean_gc:.2f}%", ha="center", va="center", fontsize=8, fontweight="bold")
la = fig.add_axes([0.62, 0.15, 0.37, 0.7]); la.set_axis_off(); la.set_xlim(0, 1); la.set_ylim(0, 1)
y = 0.97
la.text(0, y, "CDSs, outer ring forward and inner ring\nreverse strand, by COG functional group", fontsize=6.5, fontweight="bold", va="top"); y -= 0.14
rows = [(GROUPS[i][2], f"{GROUPS[i][0]} ({used[i]})") for i in range(4)] + [(GREY_L, f"No COG assigned ({used[None]})"),
        ("#3b3b3b", f"tRNA genes ({ntr})"), (BRICK, f"rRNA genes ({nrr})"), (GREEN_D, "GC content above mean"), (GREY, "GC content below mean")]
for col, lab in rows:
    la.add_patch(Rectangle((0, y - 0.035), 0.06, 0.035, color=col)); la.text(0.09, y - 0.017, lab, fontsize=6.2, va="center"); y -= 0.07
la.plot([0, 0.06], [y - 0.017] * 2, color=BRICK, lw=1.2); la.text(0.09, y - 0.017, "Cumulative GC skew (inner line)", fontsize=6.2, va="center")
save(fig, f"{outd}/Fig1_optionB_circular_COG")
print("Fig1 options ok", used.most_common(3), ncds, ntr, nrr)
