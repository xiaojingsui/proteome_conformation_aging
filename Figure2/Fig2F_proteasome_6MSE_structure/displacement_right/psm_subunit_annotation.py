"""
Subunit annotation with leader lines for the Ca-displacement proteasome figure
==============================================================================
Appends a labelled section to proteasome_map_6MSE_displacement_Rpn1Nterm.cxc.

Every label sits outside the particle silhouette and is joined to its subunit by
a leader line ending in a dot on the residue it points at, so no label overlies
density that belongs to another chain.

  camera-facing test  a Ca is camera-facing if no Ca of a DIFFERENT chain lies
                      within 6 A in projection and >= 4 A nearer the camera
  labelled set        subunits with >= MIN_FACING camera-facing Ca in this view;
                      for the two-copy CP subunits, the copy facing the camera
  anchor              the camera-facing Ca nearest that subunit's camera-facing
                      centroid in projection
  layout              labels on an ellipse about the projected particle centre,
                      each at its own subunit's angle, pushed apart to a minimum
                      angular separation. Radial placement in angular order is
                      what keeps leaders from crossing; the script scans ellipse
                      size and separation and keeps the first geometry with zero
                      leader crossings and zero label-box overlaps.

Everything below is tied to VIEW_MATRIX. Change the camera and rerun this script:
anchors, label offsets and leader geometry all move.

Outputs
  proteasome_map_6MSE_displacement_Rpn1Nterm_labelled.cxc
  PSM_subunit_label_anchors_frontview.csv
  Preview_PSM_subunit_annotation_frontview.png
"""
import os
import urllib.request

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from Bio.PDB import MMCIFParser
from matplotlib.colors import LinearSegmentedColormap
from scipy.spatial import cKDTree

GEOMETRY = "6MSE"
BASE_CXC = "proteasome_map_6MSE_displacement_Rpn1Nterm.cxc"
DISP_CSV = "PSM_displacement_resting_vs_ED2_Rpn1Nterm.csv"
OUT_CXC = "proteasome_map_6MSE_displacement_Rpn1Nterm_labelled.cxc"
SUBSTRATE_CHAINS = ("u", "v")          # deleted in the render
MIN_FACING = 30                        # camera-facing Ca needed to earn a label
MIN_MEDIAN_DISP = 20.0                 # A; label only subunits that move this much.
#                                        Per-subunit medians split cleanly: every RP
#                                        subunit is 10.0-42.9 A, every CP subunit
#                                        1.1-2.5 A. 20 A keeps the top movers; set 10
#                                        to label the whole RP, 0 to label everything.
PROJ_RADIUS, DEPTH = 6.0, 4.0          # camera-facing test
LABEL_HEIGHT, CHAR_W = 12.0, 0.62      # scene units; text width ~ CHAR_W*height*len
LEADER_GAP, FRONT_CLEARANCE = 7.0, 25.0
VIEW_MATRIX = np.array([[-0.21081, 0.96803, -0.13597, 101.93],
                        [0.82151, 0.10006, -0.56134, -240.11],
                        [-0.52979, -0.23003, -0.81634, -443.47]])

# chain -> subunit for the Dong-series chain naming shared by 6MSE/6MSK
SUBUNIT = {
    "A": "Rpt1", "B": "Rpt2", "C": "Rpt6", "D": "Rpt3", "E": "Rpt4", "F": "Rpt5",
    "G": "a1", "H": "a2", "I": "a3", "J": "a4", "K": "a5", "L": "a6", "M": "a7",
    "N": "b1", "O": "b2", "P": "b3", "Q": "b4", "R": "b5", "S": "b6", "T": "b7",
    "g": "a1", "h": "a2", "i": "a3", "j": "a4", "k": "a5", "l": "a6", "m": "a7",
    "n": "b1", "o": "b2", "p": "b3", "q": "b4", "r": "b5", "s": "b6", "t": "b7",
    "U": "Rpn2", "V": "Rpn3", "W": "Rpn5", "X": "Rpn6", "Y": "Rpn7", "Z": "Rpn8",
    "a": "Rpn9", "b": "Rpn10", "c": "Rpn11", "d": "Rpn12", "e": "Sem1", "f": "Rpn1"}


def fetch(pdb_id, directory="struct"):
    os.makedirs(directory, exist_ok=True)
    path = os.path.join(directory, f"{pdb_id}.cif")
    if not os.path.exists(path):
        urllib.request.urlretrieve(f"https://files.rcsb.org/download/{pdb_id}.cif", path)
    return path


model = MMCIFParser(QUIET=True).get_structure(GEOMETRY, fetch(GEOMETRY))[0]
R_cam, t_cam = VIEW_MATRIX[:, :3], VIEW_MATRIX[:, 3]


def to_view(xyz):
    """scene -> camera coordinates (x right, y up, z toward the viewer)"""
    return (np.atleast_2d(xyz) - t_cam) @ R_cam


def to_scene(view_xyz):
    return t_cam + R_cam @ np.asarray(view_xyz, float)


rows = []
for chain in model:
    if chain.id in SUBSTRATE_CHAINS or chain.id not in SUBUNIT:
        continue
    for res in chain:
        if res.id[0] != " " or "CA" not in res:
            continue
        rows.append((SUBUNIT[chain.id], chain.id, res.id[1], *np.array(res["CA"].coord, float)))
ca = pd.DataFrame(rows, columns=["subunit", "chain", "resi", "x", "y", "z"])
view = to_view(ca[["x", "y", "z"]].values)
ca[["vx", "vy", "vz"]] = view

# ---------------------------------------------------------------- camera-facing
neighbours = cKDTree(view[:, :2]).query_ball_point(view[:, :2], r=PROJ_RADIUS)
chain_of = ca.chain.values
occluded = np.zeros(len(ca), bool)
for i, js in enumerate(neighbours):
    for j in js:
        if chain_of[j] != chain_of[i] and view[j, 2] >= view[i, 2] + DEPTH:
            occluded[i] = True
            break
ca["facing"] = ~occluded
print(f"{len(ca)} Ca, {ca.facing.sum()} camera-facing ({100 * ca.facing.mean():.0f}%)")

disp = pd.read_csv(DISP_CSV)
median_disp = disp.groupby("subunit").disp_global_A.median()

facing_count = ca.groupby(["subunit", "chain"]).facing.sum().reset_index()
front_copy = facing_count.sort_values("facing", ascending=False).groupby("subunit").head(1)
front_copy["median_disp"] = front_copy.subunit.map(median_disp)
movers = front_copy[front_copy.median_disp >= MIN_MEDIAN_DISP]
labelled = movers[movers.facing >= MIN_FACING]
# movers that face away: labelling them would put text over another chain's density
hidden_movers = movers[movers.facing < MIN_FACING].sort_values("median_disp", ascending=False)
static = front_copy[front_copy.median_disp < MIN_MEDIAN_DISP]
print(f"{len(labelled)} of {len(movers)} subunits above {MIN_MEDIAN_DISP:.0f} A are camera-facing; "
      f"{len(static)} subunits below threshold are not labelled")

anchors = []
for row in labelled.itertuples():
    sel = ca[(ca.subunit == row.subunit) & (ca.chain == row.chain) & ca.facing]
    centre = sel[["vx", "vy"]].mean().values
    nearest = sel.loc[np.hypot(sel.vx - centre[0], sel.vy - centre[1]).idxmin()]
    anchors.append(dict(subunit=row.subunit, chain=row.chain, resi=int(nearest.resi),
                        n_facing=int(row.facing), median_disp=float(row.median_disp),
                        vx=nearest.vx, vy=nearest.vy, vz=nearest.vz))
A = pd.DataFrame(anchors)

# ---------------------------------------------------------------- label layout
centre_x, centre_y = float(np.median(view[:, 0])), float(np.median(view[:, 1]))
A["width"] = CHAR_W * LABEL_HEIGHT * A.subunit.str.len()


def crosses(p1, p2, p3, p4):
    side = lambda a, b, c: (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
    return side(p1, p2, p3) * side(p1, p2, p4) < 0 and side(p3, p4, p1) * side(p3, p4, p2) < 0


def layout(semi_x, semi_y, min_sep_deg):
    """Place labels on an ellipse at each subunit's own angle, then push apart."""
    theta = np.arctan2((A.vy - centre_y) / semi_y, (A.vx - centre_x) / semi_x).values
    order = np.argsort(theta)
    theta, ordered = theta[order], A.iloc[order].reset_index(drop=True)
    sep = np.radians(min_sep_deg)
    for _ in range(800):
        moved = False
        for i in range(len(theta)):
            j = (i + 1) % len(theta)
            gap = (theta[j] - theta[i]) % (2 * np.pi)
            if gap < sep:
                shift = (sep - gap) / 2
                theta[i] -= shift
                theta[j] += shift
                moved = True
        if not moved:
            break
    x = centre_x + semi_x * np.cos(theta)
    y = centre_y + semi_y * np.sin(theta)
    align = np.where(np.cos(theta) > 0.2, "left", np.where(np.cos(theta) < -0.2, "right", "center"))
    out = ordered.assign(theta=theta, lab_x=x, lab_y=y, ha=align)
    segments = [((r.vx, r.vy), (r.lab_x, r.lab_y)) for r in out.itertuples()]
    n_cross = sum(crosses(*segments[i], *segments[j])
                  for i in range(len(segments)) for j in range(i + 1, len(segments)))
    left = x - np.where(align == "right", out.width, np.where(align == "center", out.width / 2, 0))
    n_overlap = sum(
        not (left[i] + out.width[i] + 5 < left[j] or left[j] + out.width[j] + 5 < left[i]
             or y[i] + LABEL_HEIGHT / 2 + 5 < y[j] - LABEL_HEIGHT / 2
             or y[j] + LABEL_HEIGHT / 2 + 5 < y[i] - LABEL_HEIGHT / 2)
        for i in range(len(out)) for j in range(i + 1, len(out)))
    return out, n_cross, n_overlap


chosen = None
for semi_x in (172, 200, 230, 260):
    for semi_y in (232, 260, 290):
        for sep in (10, 12, 14):
            out, n_cross, n_overlap = layout(semi_x, semi_y, sep)
            if n_cross == 0 and n_overlap == 0:
                length = np.hypot(out.lab_x - out.vx, out.lab_y - out.vy)
                if chosen is None or length.median() < chosen[1]:
                    chosen = ((semi_x, semi_y, sep), length.median(), out)
if chosen is None:
    raise SystemExit("no crossing-free layout found - widen the ellipse scan")
(semi_x, semi_y, sep), _, LAB = chosen
LAB["leader_len"] = np.hypot(LAB.lab_x - LAB.vx, LAB.lab_y - LAB.vy)
print(f"layout: ellipse a={semi_x} b={semi_y}, min separation {sep} deg, "
      f"0 crossings, 0 label overlaps, median leader {LAB.leader_len.median():.0f} A")

step = LEADER_GAP / LAB.leader_len
LAB["end_x"] = LAB.lab_x + (LAB.vx - LAB.lab_x) * step
LAB["end_y"] = LAB.lab_y + (LAB.vy - LAB.lab_y) * step
LAB["text_x"] = LAB.lab_x - np.where(LAB.ha == "right", LAB.width,
                                     np.where(LAB.ha == "center", LAB.width / 2, 0))
LAB["text_y"] = LAB.lab_y - LABEL_HEIGHT / 2
front_z = float(view[:, 2].max()) + FRONT_CLEARANCE

# ---------------------------------------------------------------- ChimeraX
labels = [f'label #1/{r.chain}:{r.resi} residues text "{r.subunit}" height {LABEL_HEIGHT:.0f} '
          f'color black onTop true '
          f'offset {r.text_x - r.vx:.0f},{r.text_y - r.vy:.0f},{front_z - r.vz:.0f}'
          for r in LAB.itertuples()]
shapes = []
for r in LAB.itertuples():
    p0, p1 = to_scene((r.vx, r.vy, front_z)), to_scene((r.end_x, r.end_y, front_z))
    axis = p1 - p0
    height = float(np.linalg.norm(axis))
    axis = axis / height
    mid = (p0 + p1) / 2
    shapes.append(f'shape cylinder radius 0.55 height {height:.1f} '
                  f'center {mid[0]:.2f},{mid[1]:.2f},{mid[2]:.2f} '
                  f'axis {axis[0]:.4f},{axis[1]:.4f},{axis[2]:.4f} color black name "leader {r.subunit}"')
    shapes.append(f'shape sphere radius 1.9 center {p0[0]:.2f},{p0[1]:.2f},{p0[2]:.2f} '
                  f'color black name "tip {r.subunit}"')

roster = "\n".join(f"#   {r.subunit:<6} chain {r.chain}  residue {r.resi:<4} "
                   f"median {r.median_disp:>4.1f} A   {r.n_facing:>4} camera-facing Ca   "
                   f"leader {r.leader_len:>4.0f} A"
                   for r in LAB.sort_values("median_disp", ascending=False).itertuples())
away = ", ".join(f"{r.subunit} ({r.median_disp:.0f} A median, {r.facing} facing Ca)"
                 for r in hidden_movers.itertuples())
section = f"""
# --- 7. SUBUNIT ANNOTATION WITH LEADER LINES ---
# Each label sits outside the particle silhouette and is joined to its subunit by
# a leader line ending in a dot on the residue it points at, so no label overlies
# density that belongs to another chain.
#
# Labelled: only the subunits that MOVE - median Ca displacement >= {MIN_MEDIAN_DISP:.0f} A - and are
# visible in THIS view, {len(LAB)} of the {len(movers)} that clear the threshold. Per-subunit medians
# split cleanly by particle: every RP subunit is 10.0-42.9 A, every CP subunit
# 1.1-2.5 A, so the {len(static)} unlabelled subunits are the whole CP plus the RP subunits
# below {MIN_MEDIAN_DISP:.0f} A. The CP is the reference frame here, not a result - it is still
# rendered, just not annotated.
# Above threshold but facing away, so not labelled: {away}.
#
# A Ca counts as camera-facing if no Ca of a different chain lies within {PROJ_RADIUS:.0f} A in
# projection and >= {DEPTH:.0f} A nearer the camera; {ca.facing.sum():,} of {len(ca):,} Ca ({100 * ca.facing.mean():.0f}%) qualify.
# Anchor = the camera-facing Ca nearest that subunit's camera-facing centroid in
#          projection.
# Layout = labels on an ellipse (a {semi_x} A, b {semi_y} A) about the projected particle
#          centre, each at its own subunit's angle, pushed apart to a {sep} deg minimum
#          separation. Radial placement in angular order is what keeps the leaders
#          from crossing: 0 leader crossings, 0 label-box overlaps, median leader
#          {LAB.leader_len.median():.0f} A. Leaders and dots are drawn {FRONT_CLEARANCE:.0f} A in front of the particle
#          so they are never buried in the surface.
#
{roster}
#
# All of section 7 is tied to the camera in section 5. Change the view and rerun
# psm_subunit_annotation.py: anchors, offsets and leader geometry all move.

label delete

# --- 7A. LABELS ---
{chr(10).join(labels)}

# --- 7B. LEADER LINES AND ANCHOR DOTS ---
# {len(shapes)} shape models, #2 onward. 'close #2-{len(shapes) + 1}' removes them all.
{chr(10).join(shapes)}

# --- 7C. SAVE ---
save proteasome_map_6MSE_displacement_Rpn1Nterm_labelled.png width 2000 supersample 3 transparentBackground true
"""
base = open(BASE_CXC).read().replace("# --- 6. SAVE ---", "# --- 6. SAVE (unlabelled) ---")
with open(OUT_CXC, "w") as fh:
    fh.write(base + section)
LAB.to_csv("PSM_subunit_label_anchors_frontview.csv", index=False)
print(f"wrote {OUT_CXC} and PSM_subunit_label_anchors_frontview.csv")

# ---------------------------------------------------------------- preview
if True:
    value = {(r.subunit, r.residue): r.disp_global_A for r in disp.itertuples()}
    ca["disp"] = [value.get((s, n), np.nan) for s, n in zip(ca.subunit, ca.resi)]
    ramp = LinearSegmentedColormap.from_list("mono", ["#f4f4f4", "#bbbbbb", "#787878", "#393939", "#0a0a0a"])
    mpl.rcParams.update({"font.family": "sans-serif", "pdf.fonttype": 42, "svg.fonttype": "none"})
    fig, ax = plt.subplots(figsize=(5.6, 6.4))
    depth_sorted = ca.sort_values("vz")
    ax.scatter(depth_sorted.vx, depth_sorted.vy, c=np.clip(depth_sorted.disp.fillna(-1), 0, 45),
               cmap=ramp, vmin=0, vmax=45, s=3.2, lw=0, alpha=0.85, rasterized=True)
    for r in LAB.itertuples():
        ax.plot([r.vx, r.end_x], [r.vy, r.end_y], lw=0.5, color="#1a1a1a", zorder=5)
        ax.plot([r.vx], [r.vy], "o", ms=2.4, color="#1a1a1a", zorder=6)
        ax.text(r.lab_x, r.lab_y, r.subunit, fontsize=7, ha=r.ha, va="center", color="black", zorder=7)
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])
    ax.margins(0.06)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.set_title(f"Annotated: {len(LAB)} visible subunits with median C\u03b1 displacement "
                 f"\u2265 {MIN_MEDIAN_DISP:.0f} \u00c5", fontsize=7.5)
    fig.tight_layout()
    fig.savefig("Preview_PSM_subunit_annotation_frontview.png", dpi=300, facecolor="white")
    print("wrote Preview_PSM_subunit_annotation_frontview.png")
