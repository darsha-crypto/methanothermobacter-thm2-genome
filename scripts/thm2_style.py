"""Shared colours and output helper for the THM-2 figures (green / brick / gold scheme, distinct from the
KEPCO-2 and BS-1T papers of the same collection)."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
fams = [f.name for f in font_manager.fontManager.ttflist]
plt.rcParams.update({"font.family": next((f for f in ("Arial", "Liberation Sans", "DejaVu Sans") if f in fams)),
                     "pdf.fonttype": 42, "svg.fonttype": "none", "font.size": 7, "axes.linewidth": 0.6,
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6, "axes.spines.top": False,
                     "axes.spines.right": False, "legend.frameon": False})
GREEN, GREEN_D, GREEN_L = "#3a7d44", "#24502b", "#a8cfa0"
BRICK, GOLD, SLATE, LILAC, SAND = "#c8553d", "#e8a33d", "#5c6f7b", "#8e7cc3", "#efe6d2"
GREY, GREY_L = "#8a8a8a", "#d9d9d9"
CLASS = {"core": GREEN, "accessory": GOLD, "genome-specific": BRICK}
def save(fig, out, dpi=600):
    for ext in ("pdf", "svg", "png"):
        fig.savefig(f"{out}.{ext}", dpi=dpi if ext == "png" else None, bbox_inches="tight")
    plt.close(fig)
def panel(ax, letter, x=-0.12, y=1.04):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=9, fontweight="bold", va="bottom", ha="left")
