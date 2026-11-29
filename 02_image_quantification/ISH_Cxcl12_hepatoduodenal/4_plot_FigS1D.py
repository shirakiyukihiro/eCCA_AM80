#!/usr/bin/env python3
"""Figure S1(D) quantification, rebuilt at its final size.

Two things are fixed against the version that is in the figure now:
  * the markers are drawn with clip_on=False, so the points that sit at zero
    are whole circles instead of half circles cut off by the axis;
  * every line is at least 0.5 pt.

The page is made at exactly the size the panel occupies in Figure S1
(153.923 x 141.097 pt), so it is placed at 1:1 and the 8 pt type stays 8 pt.
"""
import matplotlib, glob as _glob
from matplotlib import font_manager as _fm
import os
for _f in _glob.glob(os.environ.get('FONT_DIR', 'fonts') + '/*.ttf'):
    _fm.fontManager.addfont(_f)
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

W_PT, H_PT = 153.923, 141.097
PT = 1 / 72.0
AXLW = 0.679

plt.rcParams.update({
    "font.family": "Arial",
    "font.size": 8.0,
    "mathtext.fontset": "custom",
    "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic",
    "pdf.fonttype": 42,
    "pdf.compression": 0,
    "axes.linewidth": AXLW,
})

FIELDS = [(1, 46, 417), (2, 0, 397),
          (3, 146, 1263), (3, 0, 217), (3, 548, 2369), (3, 37, 1338),
          (4, 59, 276), (4, 118, 752), (4, 290, 840)]
ANIMALS = [(1, 46, 417), (2, 0, 397), (3, 88, 1305), (4, 131, 552)]
COL = {1: "#0072B2", 2: "#E69F00", 3: "#009E73", 4: "#CC79A7"}

fig = plt.figure(figsize=(W_PT * PT, H_PT * PT))
ax = fig.add_axes([0.30, 0.175, 0.675, 0.735])

rng = np.random.default_rng(0)
for m, b, s in FIELDS:
    j = rng.uniform(-0.09, 0.09)
    ax.plot([0 + j, 1 + j], [b, s], "-", color="#cccccc", linewidth=0.5,
            zorder=1, clip_on=False)
    ax.plot([0 + j, 1 + j], [b, s], "o", markersize=2.7, markerfacecolor="none",
            markeredgecolor=COL[m], markeredgewidth=0.5, zorder=2, clip_on=False)
for m, b, s in ANIMALS:
    ax.plot([0, 1], [b, s], "-", color="#555555", linewidth=1.0, zorder=3,
            clip_on=False)
    ax.plot([0, 1], [b, s], "o", color=COL[m], markersize=4.5,
            markeredgecolor="black", markeredgewidth=0.5, zorder=4,
            clip_on=False)

ax.set_xlim(-0.4, 1.4)
ax.set_xticks([0, 1])
ax.set_xticklabels(["Biliary\narea", "Stromal\narea"])
ax.set_ylim(0, 2500)
ax.set_yticks(range(0, 2501, 500))
ax.set_ylabel("$\\it{Cxcl12}$ signals per mm$^2$", labelpad=2.0)
ax.tick_params(length=2.8, width=AXLW, pad=1.5)
for side in ("top", "right"):
    ax.spines[side].set_visible(False)

h = [plt.Line2D([], [], marker="o", linestyle="none", markersize=4.5,
                color=COL[m], markeredgecolor="black", markeredgewidth=0.5,
                label="Mouse %d" % m) for m in (1, 2, 3, 4)]
ax.legend(handles=h, loc="upper left", bbox_to_anchor=(-0.02, 1.06),
          frameon=False, fontsize=8.0, handletextpad=0.2, borderpad=0.0,
          labelspacing=0.14)

out = "output/FigS1D_Cxcl12_quantification"
fig.savefig(out + ".pdf", format="pdf", transparent=True)
fig.savefig(out + ".png", dpi=600, facecolor="white")
plt.close(fig)
assert all(s > b for _, b, s in FIELDS)
assert all(s > b for _, b, s in ANIMALS)
print("wrote %s.pdf  %.3f x %.3f pt" % (out, W_PT, H_PT))
