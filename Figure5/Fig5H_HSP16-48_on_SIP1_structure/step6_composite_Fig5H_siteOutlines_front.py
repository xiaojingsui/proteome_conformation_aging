"""
Fig 5H step 6 - composite the PyMOL renders (ts15/ts25 surfaces, identity and mask images) into the final panel with site outlines (NTR grey, dimer interface green, pocket orange, I-X-I motif pink).
Output: Fig_HSP16-48_on_SIP1_4YDZ_PKmap_siteOutlines_front_myosinTS.svg/.png
Paths of the form <INPUT_DIR>/... refer to the input files of this step (structure files downloaded
from the RCSB PDB and outputs of the preceding steps; see the README of this figure folder).
"""
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import json
import itertools
import random
import inspect
from PIL import Image
from scipy import ndimage as ndi
from contourpy import contour_generator

# ---- sequences ----
h48 = "MLMLRSPFSDSNVLDHFLDEITGSVQFPYWRNADHNSFNFSDNIGEIVNDESKFSVQLDVSHFKPEDLKIELDGRELKIEGIQEKKSEHGYSKRSFSKMILLPEDVDLTSVKSAISNEGKLQIEAPKKTNSSRSIPINFVAKH"
sip1 = "MSSLCPYTGRPTGLFRDFEDMMPYWAQRHSMLNNFNNIVPQQLNEVENTAQKFCVKLDVAAFKPEELKVNLEGHVLTIEGHHEVKTEHGFSKRSFTRQFTLPKDVDLAHIHTVINKEGQMTIDAPKTGSNTTVRALPIHTSAGHAVTQKPSSTTTTGKH"

# ---- alignment map SIP-1 -> HSP-16.48 ----
from Bio.Align import PairwiseAligner, substitution_matrices
al = PairwiseAligner()
al.substitution_matrix = substitution_matrices.load("BLOSUM62")
al.open_gap_score = -11; al.extend_gap_score = -1; al.mode = "global"
aln = al.align(sip1, h48)[0]; A_, B_ = aln[0], aln[1]
s2h = {}; i = j = 0
for a, b in zip(A_, B_):
    if a != '-': i += 1
    if b != '-': j += 1
    if a != '-' and b != '-': s2h[i] = j
h2s = {v: k for k, v in s2h.items()}

# ---- site definitions ----
sites = {
    "β4/β8 IXI pocket": [68, 70, 72, 73, 112, 113, 114, 115],
    "β6+7 dimer interface": [91, 92, 93, 94, 95, 96, 97, 98, 99, 100, 101],
    "C-term IXI motif": [135, 136, 137]
}
# Recompute from the trace logic
H = dict(b4=list(range(68,74)), b8=list(range(112,116)), b67=list(range(91,102)), ixi=[135,136,137],
         S=190, seq=h48)
sites = {
    "β4/β8 IXI pocket": H["b4"] + H["b8"],
    "β6+7 dimer interface": H["b67"],
    "C-term IXI motif": H["ixi"]
}

# ---- structmap ----
import os
D = json.load(open("inputs/structmap_sip1.json"))

# ---- site sets in SIP-1 numbering (from structmap) ----
sip_site_sets = D["sites"]

# ---- load images ----
im = {
    ("ts15", "front"): np.asarray(Image.open("<INPUT_DIR>/ts15_front.png").convert("RGBA")),
    ("ts25", "front"): np.asarray(Image.open("<INPUT_DIR>/ts25_front.png").convert("RGBA")),
    ("id",   "front"): np.asarray(Image.open("<INPUT_DIR>/id_front.png").convert("RGBA")),
}
v3 = {
    ("seg",        "front"): np.asarray(Image.open("<INPUT_DIR>/seg_front.png").convert("RGBA")),
    ("pocketfull", "front"): np.asarray(Image.open("<INPUT_DIR>/pocketfull_front.png").convert("RGBA")),
}

# ---- crop parameters ----
af = np.max([im[(t, "front")][..., 3] for t in ("ts15", "ts25")], axis=0) > 0
yy, xx = np.where(af)
mt, mb, mx = 118, 118, 14
Y0, Y1, X0, X1 = yy.min()-mt, yy.max()+mb, xx.min()-mx, xx.max()+mx

cf = {k: a[Y0:Y1, X0:X1] for k, a in im.items() if k[1] == "front"}
cf.update({k: a[Y0:Y1, X0:X1] for k, a in v3.items() if k[1] == "front"})
H2, W2 = cf[("ts15", "front")].shape[:2]
mol = cf[("id", "front")][..., 3] > 200

# ---- color masks ----
SITES = [
    ("N-terminal region",    (255, 255, 0),  "#595959"),
    ("β4/β8 IXI pocket",     (255, 0,   0),  "#E69F00"),
    ("β6+7 dimer interface", (0,   255, 0),  "#009E73"),
    ("C-term IXI motif",     (0,   0,   255),"#CC79A7"),
]
SITECOL = {n: c for n, _, c in SITES}

def colmask(img, rgb, tol=90):
    a = img.astype(int)
    return (np.abs(a[..., :3] - np.array(rgb)).sum(-1) < tol) & (a[..., 3] > 200)

mk = {n: colmask(cf[("id", "front")], rgb) for n, rgb, _ in SITES}
seg2   = colmask(cf[("seg",        "front")], (255, 0, 255))
foot2  = colmask(cf[("pocketfull", "front")], (255, 0,   0))

# ---- purple / cyan detection ----
a_img = cf[("ts15", "front")].astype(float)
R, G, B, A = a_img[...,0], a_img[...,1], a_img[...,2], a_img[...,3]
purple = (A > 200) & (B > 60) & (G < 0.6*B) & (R > 0.55*B) & (R < 1.1*B)

# ---- site target masks ----
def big_comps(mask, minpx=5000):
    lab, n = ndi.label(mask)
    return [lab == i for i in range(1, n+1) if (lab == i).sum() >= minpx]

pock_fp = [ndi.binary_fill_holes(c) for c in big_comps(foot2, 2000)]

T2 = {}
T2["β4/β8 IXI pocket"]  = [mk["β4/β8 IXI pocket"]  & ndi.binary_dilation(fp, iterations=6) for fp in pock_fp]
T2["C-term IXI motif"]   = [max(big_comps(mk["C-term IXI motif"] & seg2, 8000), key=lambda c: c.sum())]

T = {
    "β4/β8 IXI pocket":     [mk["β4/β8 IXI pocket"] & ndi.binary_dilation(fp, iterations=6) for fp in pock_fp],
    "C-term IXI motif":     big_comps(mk["C-term IXI motif"] & seg2, 8000),
    "β6+7 dimer interface": [max(big_comps(mk["β6+7 dimer interface"], 2000), key=lambda c: c.sum())],
    "N-terminal region":    [max(big_comps(mk["N-terminal region"], 2000), key=lambda c: c.sum())],
}

# ---- layout constants ----
FS = 5.0; FW = 3.4; lm, rm, gap = 0.05, 0.03, 0.05
colw = (FW - lm - rm - gap) / 2
ppi = W2 / colw

# ---- text box sizes ----
figt = plt.figure(figsize=(2, 1)); rt = figt.canvas.get_renderer(); sizes = {}
for n in T:
    t = figt.text(0, 0, n, fontsize=FS, family="Arial")
    bb = t.get_window_extent(rt)
    sizes[n] = (bb.width / figt.dpi * ppi, bb.height / figt.dpi * ppi)
plt.close(figt)

names = list(T)

# ---- label placement helpers ----
molpad = ndi.binary_dilation(mol, iterations=10)
integ = np.cumsum(np.cumsum(molpad, 0), 1)

def box_hits(x0, y0, x1, y1):
    x0, y0, x1, y1 = int(x0), int(y0), int(x1), int(y1)
    s = integ[y1, x1]
    if y0 > 0: s -= integ[y0-1, x1]
    if x0 > 0: s -= integ[y1, x0-1]
    if x0 > 0 and y0 > 0: s += integ[y0-1, x0-1]
    return s

def interior_pts2(c, step=4):
    dt = ndi.distance_transform_edt(c)
    thr = min(10, dt.max() * 0.6)
    ys_, xs_ = np.where(dt >= thr)
    return np.c_[xs_, ys_][::step]

TP2 = {n: list(T[n]) for n in T}
for n in ("β4/β8 IXI pocket", "C-term IXI motif"):
    TP2[n] = [interior_pts2(max(big_comps(cp, 1), key=lambda x: x.sum())) for cp in T2[n]]

def leader(box, pts, owncomp):
    x0, y0, x1, y1 = box
    px = np.clip(pts[:, 0], x0, x1); py = np.clip(pts[:, 1], y0, y1)
    d = np.hypot(pts[:, 0] - px, pts[:, 1] - py); k = int(np.argmin(d))
    a = (float(px[k]), float(py[k])); b = (float(pts[k, 0]), float(pts[k, 1]))
    m = max(int(d[k]/2), 2)
    sx = np.linspace(a[0], b[0], m).round().astype(int)
    sy = np.linspace(a[1], b[1], m).round().astype(int)
    over = (mol[sy, sx] & ~owncomp[sy, sx]).sum() * 2
    return a, b, float(d[k]), float(over)

def segx(p, q, r, s):
    def ccw(a, b, c): return (c[1]-a[1])*(b[0]-a[0]) > (b[1]-a[1])*(c[0]-a[0])
    return ccw(p,r,s) != ccw(q,r,s) and ccw(p,q,r) != ccw(p,q,s)

def seg_box(p, q, box, pad=8):
    x0, y0, x1, y1 = box; n_ = 40
    xs_ = np.linspace(p[0], q[0], n_); ys_ = np.linspace(p[1], q[1], n_)
    return bool(((xs_ > x0-pad) & (xs_ < x1+pad) & (ys_ > y0-pad) & (ys_ < y1+pad)).any())

def seg_min_dist(p, q, r, s, n_=30):
    t = np.linspace(0, 1, n_)[:, None]
    A_ = np.array(p)[None] + t*(np.array(q)-np.array(p))[None]
    B_ = np.array(r)[None] + t*(np.array(s)-np.array(r))[None]
    return float(np.sqrt(((A_[:, None, :] - B_[None, :, :])**2).sum(-1)).min())

zone = {
    "β4/β8 IXI pocket":     lambda b: b[1] >= 0.72*H2,
    "C-term IXI motif":     lambda b: b[3] <= 0.34*H2,
    "β6+7 dimer interface": lambda b: True,
    "N-terminal region":    lambda b: True,
}

cands2 = {}
for n, (w, h) in sizes.items():
    L = []
    for y in range(6, int(H2-h-6), 18):
        for x in range(6, int(W2-w-6), 18):
            box = (x, y, x+w, y+h)
            if not zone[n](box) or box_hits(*box) > 0: continue
            ld = [leader(box, TP2[n][i], T[n][i]) for i in range(len(T[n]))]
            L.append((sum(l[3] for l in ld) + 0.25*sum(l[2] for l in ld), box, ld))
    L.sort(key=lambda z: z[0])
    cands2[n] = L[:220]

CLEAR = 34

def pair_pen2(A, B):
    pen = 0; (_, ba, la), (_, bb, lb) = A, B
    if not (ba[2]+14 < bb[0] or bb[2]+14 < ba[0] or ba[3]+10 < bb[1] or bb[3]+10 < ba[1]): pen += 1e6
    for l1 in la:
        for l2 in lb:
            if segx(l1[0], l1[1], l2[0], l2[1]): pen += 1e5
        if seg_box(l1[0], l1[1], bb, pad=14): pen += 1e5
    for l2 in lb:
        if seg_box(l2[0], l2[1], ba, pad=14): pen += 1e5
    return pen

def pair_pen3(A, B):
    pen = pair_pen2(A, B)
    for l1 in A[2]:
        for l2 in B[2]:
            if seg_min_dist(l1[0], l1[1], l2[0], l2[1]) < CLEAR: pen += 1e5
    return pen

from functools import lru_cache

@lru_cache(maxsize=None)
def pp(na, ka, nb, kb):
    return pair_pen3(cands2[na][ka], cands2[nb][kb])

random.seed(2); best = None
for restart in range(40):
    if best and restart % 4 == 1:
        sel = {n: best[1][n] for n in names}
    elif restart == 0:
        sel = {n: 0 for n in names}
    else:
        sel = {n: random.randrange(len(cands2[n])) for n in names}
    for sweep in range(8):
        changed = False
        for n in names:
            cur = sel[n]
            costs = [cands2[n][k][0] + sum(pp(n, k, o, sel[o]) for o in names if o != n)
                     for k in range(len(cands2[n]))]
            sel[n] = int(np.argmin(costs)); changed |= (sel[n] != cur)
        if not changed: break
    tc = sum(cands2[n][sel[n]][0] for n in names) + sum(pp(a, sel[a], b, sel[b]) for a, b in itertools.combinations(names, 2))
    if best is None or tc < best[0]: best = (tc, dict(sel))

place = {n: cands2[n][best[1][n]] for n in names}

# ---- nudge leader endpoints onto purple patches ----
def which(n, i):
    for k, l in enumerate(place[n][2]):
        b = l[1]
        if T[n][i][int(b[1]), int(b[0])]: return k
    return None

orig = {"①": (1052, 341), "②": (507, 709), "③": (561, 738), "④": (881, 458)}
spec = {
    "①": ("C-term IXI motif",   0, -1, purple & mk["C-term IXI motif"]),
    "②": ("C-term IXI motif",   1, +1, T2["C-term IXI motif"][1]),
    "③": ("β4/β8 IXI pocket",  1, -1, T2["β4/β8 IXI pocket"][1]),
    "④": ("β4/β8 IXI pocket",  0, -1, T2["β4/β8 IXI pocket"][0]),
}
lead_idx = {
    "①": ("C-term IXI motif",  0),
    "②": ("C-term IXI motif",  1),
    "③": ("β4/β8 IXI pocket", 1),
    "④": ("β4/β8 IXI pocket", 0),
}
dtp = ndi.distance_transform_edt(purple)
for pin, (n, i, sgn, mask) in spec.items():
    x0_, y0_ = orig[pin]; dt = ndi.distance_transform_edt(mask); best_local = None
    for dy in range(14, 41):
        for dx in range(-12, 13):
            x, y = x0_ + dx, y0_ + sgn*dy
            if not (0 <= x < W2 and 0 <= y < H2): continue
            sc = min(dt[y, x], 16) - 0.02*abs(dx) - 0.01*abs(dy - 26)
            if best_local is None or sc > best_local[0]: best_local = (sc, x, y, dt[y, x])
    _, x, y, d = best_local
    nlab, k = lead_idx[pin]; c, box, ld = place[nlab]; ld = list(ld); a, b, dd, o = ld[k]
    if pin != "②": a = (float(np.clip(x, box[0], box[2])), a[1])
    ld[k] = (a, (float(x), float(y)), float(np.hypot(x-a[0], y-a[1])), o)
    place[nlab] = (c, box, ld)

# ---- pocket outline function ----
def pocket_outline2(ax, col, lw=0.8):
    keep = np.zeros_like(foot2)
    for c in big_comps(foot2, 2000): keep |= ndi.binary_fill_holes(c)
    sm = ndi.gaussian_filter(keep.astype(float), 2.5)
    cover = ndi.binary_dilation(seg2, iterations=1); nl = 0
    for line in contour_generator(z=sm).lines(0.5):
        if len(line) < 150: continue
        nl += 1
        xi = np.clip(np.round(line[:, 0]).astype(int), 0, W2-1)
        yi = np.clip(np.round(line[:, 1]).astype(int), 0, H2-1)
        hid = ndi.median_filter(cover[yi, xi].astype(np.uint8), size=11, mode="wrap").astype(bool)
        idx = np.concatenate(([0], np.flatnonzero(np.diff(hid.astype(int)))+1, [len(line)]))
        for a, b in zip(idx[:-1], idx[1:]):
            s = line[a:min(b+1, len(line))]
            ax.plot(s[:, 0], s[:, 1], color=col, lw=lw,
                    ls=((0, (2.0, 1.5)) if hid[a] else "-"),
                    solid_capstyle="butt" if hid[a] else "round", zorder=4)
    return nl

hdr = [("myo-ts/WT 15 °C", "#d95f0e"), ("myo-ts/WT 25 °C", "#c994c7")]
hs = [
    mpatches.Patch(facecolor=c, edgecolor=("0.6" if c=="#EEEEEE" else "none"), linewidth=0.3, label=l)
    for c, l in [("#7B3294", "> 2-fold protected"), ("#00AEEF", "> 2-fold exposed"),
                 ("#EEEEEE", "not significant or not detected")]
]

mpl.rcParams.update({
    "font.family": "Arial", "font.size": FS, "svg.fonttype": "none",
    "pdf.fonttype": 42, "mathtext.default": "regular"
})

def draw_front():
    rowh = colw * H2 / W2; top = 0.17; leg_h = 0.62; FH = top + rowh + leg_h
    fig = plt.figure(figsize=(FW, FH)); axes = {}
    for j, t in enumerate(("ts15", "ts25")):
        xL = lm + j*(colw + gap)
        ax = fig.add_axes([xL/FW, (FH-top-rowh)/FH, colw/FW, rowh/FH]); axes[t] = ax
        ax.imshow(cf[(t, "front")], interpolation="lanczos")
        for name, _, col in SITES:
            if name == "β4/β8 IXI pocket":
                npock = pocket_outline2(ax, col); continue
            sm = ndi.gaussian_filter(mk[name].astype(float), 2.5)
            if sm.max() > 0.5: ax.contour(sm, levels=[0.5], colors=[col], linewidths=0.8, zorder=5)
        if True:
            for name in names:
                _, box, ld = place[name]
                ax.text(box[0], (box[1]+box[3])/2, name, ha="left", va="center", fontsize=FS, color="black", zorder=8)
                for a, b, d, o in ld:
                    ax.plot([a[0], b[0]], [a[1], b[1]], color=SITECOL[name], lw=0.7,
                            solid_capstyle="round", zorder=6)
                    ax.plot([b[0]], [b[1]], marker="o", ms=2.2, mfc=SITECOL[name],
                            mec="white", mew=0.3, zorder=7)
        ax.set_xlim(-0.5, W2-0.5); ax.set_ylim(H2-0.5, -0.5); ax.axis("off")
        fig.text((xL + colw/2)/FW, (FH-top+0.045)/FH, hdr[j][0],
                 ha="center", va="bottom", fontsize=FS, color=hdr[j][1], fontweight="bold")
    fig.legend(handles=hs, loc="upper left", bbox_to_anchor=((lm+0.08)/FW, (leg_h-0.05)/FH),
               ncol=1, frameon=False, fontsize=FS, handlelength=1.1, handleheight=0.9,
               handletextpad=0.5, labelspacing=0.35, borderaxespad=0, borderpad=0)
    fig.text((lm+colw+gap)/FW, (leg_h-0.06)/FH,
             "Outlines mark the functional sites.\nPocket outline is dashed where a docked motif\n"
             "covers it. Motif outlines include neighbours' docked\nsegments and the dimer's own C-terminal tails.\n"
             "Structure: SIP-1 dimer with docked C-terminal\nsegments (PDB 4YDZ); HSP-16.48 by alignment.",
             ha="left", va="top", fontsize=FS, color="#737373", linespacing=1.25)
    return fig, axes, FH, npock

fig, axes, FH, npock = draw_front()
outf = "Fig_HSP16-48_on_SIP1_4YDZ_PKmap_siteOutlines_front_myosinTS"
fig.savefig(outf + ".png", dpi=600)
fig.savefig(outf + ".svg")