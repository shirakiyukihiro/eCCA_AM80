#!/usr/bin/env python3
"""Figure 7B, quantification panel -- rebuilt to match Figure 7's other panels.

  * every label 10 pt, the p value 8 pt (Figure 7's convention)
  * one line weight, 1.0 pt, for the axis, the ticks and the significance bar
  * the significance mark is a plain horizontal rule, no descenders
  * Arial, pure black, DeviceRGB
"""
import csv, math
import matplotlib
matplotlib.use("Agg")
import glob
import matplotlib.font_manager as fm
import os
for _f in glob.glob(os.environ.get("FONT_DIR", "fonts") + "/*.ttf"):
    fm.fontManager.addfont(_f)
import matplotlib.pyplot as plt
from matplotlib import rcParams
from matplotlib.ticker import FixedLocator, FixedFormatter, NullFormatter

LW = 1.0
rcParams["font.family"] = "Arial"
rcParams["pdf.fonttype"] = 42
rcParams["pdf.compression"] = 0
rcParams["axes.linewidth"] = LW
rcParams["mathtext.fontset"] = "custom"
for k in ("mathtext.rm", "mathtext.bf", "mathtext.sf"):
    rcParams[k] = "Arial"
rcParams["mathtext.it"] = "Arial:italic"

SRC = "data/ISH_Islr_Am80_subcutaneous.csv"
KEY = "density_min3"
BLACK = (0.0, 0.0, 0.0)

fields = {}
for r in csv.DictReader(open(SRC)):
    fields.setdefault((r["group"], r["mouse"]), []).append(float(r[KEY]))

groups = ["DMSO", "AM80"]
label = {"DMSO": "Vehicle", "AM80": "Am80"}
colour = {"DMSO": "#6e6e6e", "AM80": "#e7211a"}

fig, ax = plt.subplots(figsize=(1.95, 2.00))
for i, g in enumerate(groups):
    mice = sorted(k[1] for k in fields if k[0] == g)
    means = []
    for j, m in enumerate(mice):
        v = fields[(g, m)]
        x = i + (j - (len(mice) - 1) / 2) * 0.115
        ax.scatter([x] * len(v), v, s=1.8, color=colour[g], alpha=0.30,
                   linewidths=0, zorder=2)
        mu = sum(v) / len(v)
        means.append(mu)
        ax.scatter([x], [mu], s=11, color=colour[g], linewidths=0, zorder=4)
    gm = math.exp(sum(math.log(x) for x in means) / len(means))
    ax.plot([i - 0.30, i + 0.30], [gm, gm], color=colour[g], lw=LW, zorder=3,
            solid_capstyle="butt")
    print("%-5s n=%d mice  geo-mean of mouse means = %.0f /mm2" % (g, len(mice), gm))

ax.set_yscale("log")
ax.set_ylim(100, 60000)
ax.set_xlim(-0.55, 1.55)
ax.set_xticks([0, 1])
ax.set_xticklabels([label[g] for g in groups], fontsize=10, color=BLACK)
ax.set_ylabel("Meflin ($\\it{Islr}$) dots (/mm$^{2}$)", fontsize=10, color=BLACK)
ax.yaxis.set_major_locator(FixedLocator([100, 1000, 10000]))
ax.yaxis.set_major_formatter(FixedFormatter(["100", "1,000", "10,000"]))
ax.yaxis.set_minor_formatter(NullFormatter())
ax.tick_params(axis="both", labelsize=10, colors=BLACK, width=LW, length=3.0)
ax.tick_params(axis="y", which="minor", length=0)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
for s in ("left", "bottom"):
    ax.spines[s].set_color(BLACK)

y = 24000
ax.plot([0, 1], [y, y], lw=LW, color=BLACK, clip_on=False, zorder=5,
        solid_capstyle="butt")
ax.text(0.5, y * 1.18, "$\\it{p}$ = 0.023", ha="center", va="bottom",
        fontsize=8, color=BLACK)

fig.subplots_adjust(left=0.385, right=0.985, top=0.88, bottom=0.165)
fig.patch.set_visible(False)
ax.patch.set_visible(False)
fig.savefig("output/Figure_7B_Islr_dots.pdf", transparent=True)
fig.savefig("output/Figure_7B_Islr_dots.png", dpi=600, facecolor="white")
print("size pt:", 1.95 * 72, 2.00 * 72)
