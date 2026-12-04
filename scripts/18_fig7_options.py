#!/usr/bin/env python3
"""Fig. 7 options for THM-2 from the FastQC v0.12.1 report of SRA run SRR13558089.
A: a, read-length distribution weighted by bases with the cumulative share of bases and the read N50;
   b, per-read mean quality as a horizontal bar chart; c, per-position base quality as a median line with an IQR band.
B: a, read-length distribution as a step histogram on a log scale; b, cumulative distribution of the per-read mean quality;
   c, per-position base quality as a heat strip of the median.
Usage: python scripts/18_fig7_options.py data/read_qc/raw_subreads_SRR13558089_fastqc_data.txt <out_dir>"""
import sys, numpy as np
sys.path.insert(0, "scripts")
from thm2_style import *
import matplotlib.pyplot as plt
def module(path, name):
    rows, on = [], False
    for line in open(path):
        line = line.rstrip("\n")
        if line.startswith(">>" + name): on = True; continue
        if on and line.startswith(">>END_MODULE"): break
        if on and not line.startswith("#"): rows.append(line.split("\t"))
    return rows
def mid(r):
    a, _, b = r.partition("-"); return (float(a) + float(b or a)) / 2
pb, outd = sys.argv[1:3]
L = module(pb, "Sequence Length Distribution")
lo = np.array([float(r[0].partition("-")[0]) for r in L]) / 1000; hi = np.array([float(r[0].partition("-")[2] or r[0]) for r in L]) / 1000
cnt = np.array([float(r[1]) for r in L]); bases = cnt * (lo + hi) / 2
cumb = np.cumsum(bases) / bases.sum(); n50 = 14.997  # read N50 from the SRA run, Table 1
Q = [(float(q), float(c)) for q, c in module(pb, "Per sequence quality scores")]; tot = sum(c for _, c in Q)
B = [r for r in module(pb, "Per base sequence quality") if r[3] != "NaN"]
XM = 35; B = [r for r in B if mid(r[0]) / 1000 <= XM]
x = np.array([mid(r[0]) / 1000 for r in B]); med = np.array([float(r[2]) for r in B]); mean = np.array([float(r[1]) for r in B])
q1 = np.array([float(r[3]) for r in B]); q3 = np.array([float(r[4]) for r in B])
# ---------- A
fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.4), gridspec_kw={"width_ratios": [1.5, 1, 1.3], "wspace": 0.8})
ax = axs[0]
ax.fill_between(np.r_[lo, hi[-1]], np.r_[bases / 1e6, 0], step="post", color=GREEN_L, lw=0)
ax.step(np.r_[lo, hi[-1]], np.r_[bases / 1e6, 0], where="post", color=GREEN_D, lw=0.6)
ax.set_xlim(0, 40); ax.set_xlabel("Read length (kb)"); ax.set_ylabel("Bases in 1-kb bin (Mb)")
a2 = ax.twinx(); a2.plot(hi, 100 * cumb, color=BRICK, lw=1); a2.set_ylim(0, 100); a2.set_ylabel("Cumulative bases (%)", color=BRICK)
a2.spines["right"].set_visible(True); a2.tick_params(axis="y", colors=BRICK)
ax.axvline(n50, color=GOLD, lw=0.8, ls="--"); ax.text(n50 + 0.8, ax.get_ylim()[1] * 0.5, f"Read N50 {n50:.1f} kb", fontsize=6, color=GOLD)
panel(ax, "a", x=-0.3, y=1.03)
ax = axs[1]
qs = [q for q, _ in Q]; ax.barh(qs, [100 * c / tot for _, c in Q], color=SLATE, height=0.75)
ax.set_ylabel("Mean quality of read (Phred)"); ax.set_xlabel("Reads (%)"); ax.set_ylim(-0.5, max(q for q, c in Q if c / tot > 0.001) + 1.5)
panel(ax, "b", x=-0.42, y=1.03)
ax = axs[2]
ax.fill_between(x, q1, q3, color=GOLD, alpha=0.35, lw=0, label="Interquartile range"); ax.plot(x, mean, color=GREEN_D, lw=1, label="Mean")
ax.set_xlim(0, XM); ax.set_ylim(0, 16); ax.set_xlabel("Position in read (kb)"); ax.set_ylabel("Base quality (Phred)")
ax.legend(fontsize=5.8, loc="lower right"); panel(ax, "c", x=-0.3, y=1.03)
save(fig, f"{outd}/Fig7_optionA_bases_ribbon")
# ---------- B
fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.4), gridspec_kw={"width_ratios": [1.4, 1.1, 1.3], "wspace": 0.45})
ax = axs[0]; ax.step(np.r_[lo, hi[-1]], np.r_[cnt, cnt[-1]], where="post", color=GREEN_D, lw=0.9); ax.set_yscale("log")
ax.set_xlim(0, hi.max()); ax.set_xlabel("Read length (kb)"); ax.set_ylabel("Reads per 1-kb bin"); panel(ax, "a", x=-0.3, y=1.03)
ax = axs[1]; cq = np.cumsum([c for _, c in Q]) / tot * 100
ax.step(qs, cq, where="post", color=BRICK, lw=1.1); ax.set_ylim(0, 101); ax.set_xlim(0, max(qs))
ax.set_xlabel("Mean quality of read (Phred)"); ax.set_ylabel("Cumulative reads (%)"); ax.grid(color=GREY_L, lw=0.4, ls=":")
panel(ax, "b", x=-0.35, y=1.03)
ax = axs[2]; im = ax.imshow(np.vstack([q1, med, q3]), aspect="auto", cmap="YlGn", extent=[x[0], x[-1], 2.5, -0.5], vmin=0, vmax=15)
ax.set_yticks([0, 1, 2]); ax.set_yticklabels(["Lower quartile", "Median", "Upper quartile"], fontsize=6); ax.set_xlabel("Position in read (kb)")
cb = fig.colorbar(im, ax=ax, fraction=0.05, pad=0.03); cb.set_label("Phred", fontsize=6); cb.ax.tick_params(labelsize=5.5)
panel(ax, "c", x=-0.55, y=1.03)
save(fig, f"{outd}/Fig7_optionB_log_ecdf_heatstrip")
print("Fig7 ok N50", n50)
