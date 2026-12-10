"""
Label the conformationally changed subunits on the Ca-displacement panel
========================================================================
Input  : the ChimeraX render proteasome_map_6MSE_displacement_Rpn1Nterm.png
         (6MSE geometry, camera in section 5 of the matching .cxc)
Roster : the 26S subunits carried in panel D of the LiP-MS figure
         (PSM_panelD_track_counts.csv) - the subunits with age-changed peptides.
         rpn-13 is in the panel but is not modelled in 6MSE, so it cannot be
         labelled on the structure.
Anchors: a painter's-algorithm z-buffer over the same perspective camera as the
         render assigns every image pixel to the chain owning the frontmost
         surface. A subunit's anchor is the point of its visible region that is
         furthest from that region's edge, so the leader dot always sits inside
         the subunit's own surface, never on a neighbour's.
Tiers  : subunits holding >= MIN_VIS_FRAC of the visible particle are labelled
         in black; those that are largely behind other subunits in this view are
         labelled in grey, leader and dot included.
Outputs: Fig_PSM_displacement_changed_subunits.{png,svg}
         PSM_changed_subunit_label_anchors.csv
"""
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

MIN_VIS_FRAC = 0.015          # visible-surface share needed for a black label
LAB_FS, TICK_FS = 7.0, 6.0
GAP = 118.0                   # minimum vertical separation of labels, image px
XL, XR = 398.0, 1500.0        # label columns, image px
RAMP = ["#f4f4f4", "#bbbbbb", "#787878", "#393939", "#0a0a0a"]

mpl.rcParams.update({"font.family": "sans-serif",
                     "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
                     "pdf.fonttype": 42, "svg.fonttype": "none"})

LAB = VIS.merge(A[["worm", "resi"]], on="worm", how="left")
LAB["visible"] = LAB.vis_frac_of_particle >= MIN_VIS_FRAC
cx_particle = float((ca.px.min() + ca.px.max()) / 2)
LAB["side"] = np.where(LAB.ax < cx_particle, "L", "R")


def stack(y0, n, lo, hi):
    """push labels apart to GAP while staying in [lo, hi] and keeping order"""
    y = np.asarray(y0, float).copy()
    for _ in range(500):
        moved = False
        for i in range(n - 1):
            d = y[i + 1] - y[i]
            if d < GAP:
                s = (GAP - d) / 2
                y[i] -= s
                y[i + 1] += s
                moved = True
        y = np.clip(y, lo, hi)
        if not moved:
            break
    return y


rows = []
for side in ("L", "R"):
    s = LAB[LAB.side == side].sort_values("ay").reset_index(drop=True)
    s["lab_y"] = stack(s.ay.values, len(s), 60.0, 1000.0)
    s["lab_x"] = XL if side == "L" else XR
    s["ha"] = "right" if side == "L" else "left"
    rows.append(s)
LAB = pd.concat(rows, ignore_index=True).sort_values("vis_frac_of_particle",
                                                     ascending=False)

FW = 3.0
PX_IN = FW / 2090.0                      # canvas 2090 px wide -> inches
IMG_H = 1730 * PX_IN
CB_H = 0.62
fig = plt.figure(figsize=(FW, IMG_H + CB_H), dpi=300)
ax = fig.add_axes([0, CB_H / (IMG_H + CB_H), 1, IMG_H / (IMG_H + CB_H)])
ax.imshow(img, interpolation="antialiased")
ax.set_xlim(-45, 2045)
ax.set_ylim(1685, -45)
ax.axis("off")

for r in LAB.itertuples():
    col = "black" if r.visible else "0.45"
    pad = 14 if r.ha == "right" else -14
    ax.annotate("", xy=(r.ax, r.ay), xytext=(r.lab_x + pad, r.lab_y),
                arrowprops=dict(arrowstyle="-", color=col, lw=0.45,
                                shrinkA=0, shrinkB=0))
    ax.plot([r.ax], [r.ay], "o", ms=1.9, color=col, mew=0, zorder=6)
    ax.text(r.lab_x, r.lab_y, r.worm, fontsize=LAB_FS, ha=r.ha, va="center",
            color=col, fontweight="bold", zorder=7)

cax = fig.add_axes([0.20, 0.072, 0.60, 0.028])
ramp = LinearSegmentedColormap.from_list("mono", RAMP)
cax.imshow(np.linspace(0, 1, 256)[None, :], aspect="auto", cmap=ramp)
cax.set_yticks([])
cax.set_xticks(np.array([0, 15, 30, 45]) / 45 * 255)
cax.set_xticklabels(["0", "15", "30", "\u226545"], fontsize=TICK_FS)
cax.tick_params(axis="x", length=1.8, width=0.5, pad=1)
for sp in cax.spines.values():
    sp.set_linewidth(0.5)
    sp.set_color("0.3")
fig.text(0.50, 0.155, "C\u03b1 displacement (\u00c5)", fontsize=TICK_FS + 0.4,
         ha="center", va="bottom")

fig.savefig("Fig_PSM_displacement_changed_subunits.png", dpi=600,
            facecolor="white")
fig.savefig("Fig_PSM_displacement_changed_subunits.svg", format="svg",
            facecolor="white")
out = LAB[["worm", "human", "chain", "resi", "vis_px", "vis_frac_of_particle",
           "inset_px", "ax", "ay", "lab_x", "lab_y", "side", "visible"]].copy()
out["median_disp_A"] = out.worm.map(A.set_index("worm").median_disp_A)
out.rename(columns={"worm": "subunit", "human": "human_subunit",
                    "chain": "chain_6MSE", "resi": "anchor_residue_human",
                    "ax": "anchor_x_px", "ay": "anchor_y_px",
                    "visible": "black_label"}).round(3).to_csv(
    "PSM_changed_subunit_label_anchors.csv", index=False)
print(out[["worm", "chain", "vis_frac_of_particle", "side", "visible"]]
      .round(3).to_string(index=False))
