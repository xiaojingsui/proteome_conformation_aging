import pandas as pd
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
import warnings
import os
import urllib.request

warnings.simplefilter("ignore")

from Bio import Align

def apply_figure_style(*, frame="open", font=None, sizes=(8, 7, 6), grid=False):
    import matplotlib as mpl
    if frame not in ("open", "boxed", "none"):
        raise ValueError(f"frame must be 'open'|'boxed'|'none', got {frame!r}")
    try:
        import os, sys, glob, matplotlib.font_manager as fm
        fdir = os.path.join(os.environ.get("CONDA_PREFIX") or sys.prefix, "fonts")
        if os.path.isdir(fdir):
            known = {f.fname for f in fm.fontManager.ttflist}
            for f in glob.glob(os.path.join(fdir, "*.ttf")):
                if f not in known:
                    fm.fontManager.addfont(f)
    except Exception:
        pass
    base, secondary, tick = sizes
    boxed = (frame == "boxed")
    rc = {
        "font.family": "sans-serif",
        "font.size": base,
        "axes.labelsize": base,
        "axes.titlesize": base,
        "legend.fontsize": secondary,
        "xtick.labelsize": tick,
        "ytick.labelsize": tick,
        "axes.linewidth": 0.6,
        "xtick.direction": "out", "ytick.direction": "out",
        "xtick.major.size": 3, "ytick.major.size": 3,
        "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "axes.spines.top": boxed, "axes.spines.right": boxed,
        "axes.spines.left": frame != "none", "axes.spines.bottom": frame != "none",
        "axes.grid": bool(grid),
        "legend.frameon": False,
        "figure.dpi": 200,
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
        "axes.titleweight": "normal",
        "axes.titlelocation": "left",
        "axes.labelweight": "normal",
        "lines.linewidth": 1.2,
        "patch.linewidth": 0.6,
        "pdf.fonttype": 42, "ps.fonttype": 42,
    }
    if font:
        rc["font.sans-serif"] = [font, "DejaVu Sans"]
    mpl.rcParams.update(rc)

apply_figure_style(sizes=(8, 7, 6))

# Load sequences
def read_fasta(path):
    return ''.join(l for l in open(path).read().split('\n')[1:] if l and not l.startswith('>'))

hs = read_fasta('<INPUT_DIR>/P07900.fasta')
ce = read_fasta('<INPUT_DIR>/Q18688.fasta')

alB = Align.PairwiseAligner(open_gap_score=-11, extend_gap_score=-1,
        substitution_matrix=Align.substitution_matrices.load("BLOSUM62"))
a = alB.align(ce, hs)[0]
ce2hs = {s0+k+1: t0+k+1 for (s0,s1),(t0,t1) in zip(*a.aligned) for k in range(s1-s0)}
hs2ce = {v: k for k, v in ce2hs.items()}

# Load data
d_p2f = pd.read_csv('inputs/HSP90_peptides_2fold_FDR05.csv')
d_psig = pd.read_csv('inputs/HSP90_significant_peptides.csv')
d_atp = pd.read_csv('inputs/HSP90_ATP_pocket_human_7KRJ.csv')
d_gr = pd.read_csv('inputs/HSP90_GR_interfaces_1_2_3.csv')
ipw = pd.read_csv('inputs/PSM_interpro_domains_worm.csv')

lab_extra = {r.ipr: r.figure_label for r in ipw.itertuples()
             if isinstance(getattr(r, "figure_label", None), str) and r.figure_label.strip()}

SITES_H = {"ATP pocket": None, "Client (GR)": None,
           "HSP70": [53,57,60,61,64,216] + [332,333,334,336,414,418,419],
           "HOP/STI1": [320,349,606,614,728,729,730,731,732],
           "p23": [31,41,122,124,146,165,166,192,332,334,393,395,405,407,408,411,414]}
trk90 = {"ATP pocket": sorted(set(d_atp.ce_pos.astype(int))),
         "Client (GR)": sorted(set(d_gr.ce_pos.astype(int)))}
for k, hl in SITES_H.items():
    if hl: trk90[k] = sorted({hs2ce[h] for h in hl if h in hs2ce})
ORD90 = ["ATP pocket", "Client (GR)", "HSP70", "HOP/STI1", "p23"]
ORD3 = ["ATP pocket", "Client (GR)", "HOP/STI1"]

pep90 = d_p2f.rename(columns={"Start position":"start","End position":"end"})[["start","end","protection"]]
pep90 = pep90.assign(subunit="daf-21", value=pep90.protection)[["subunit","start","end","value"]]
cov90 = set()
for r in d_psig.itertuples():
    cov90 |= set(range(int(getattr(r, "_2")), int(getattr(r, "_3")) + 1))

lengths = {}
covered = {}
lengths["daf-21"] = len(ce)
covered["daf-21"] = cov90
peps90 = pep90

S90 = pd.concat([pd.DataFrame({"subunit":"daf-21","residue":trk90[k],"track":k}) for k in ORD90],
                ignore_index=True)

# Panel drawing
# Colors
PU = "#764394"
CY = "#00aeef"
NS = "#b0b0b0"
NC = "#e0e1e1"
DOM_F = "#7a9fc2"
REP_F = "#a8c8a0"
SF_E  = "#888888"
SITE_F = "#f0c060"

H_PEP = 0.17
H_TRK = 0.095
H_SF  = 0.070
H_DOM = 0.070
H_AX  = 0.0
G_SUB = 0.025
G_TIER= 0.018
G_BLK = 0.060
H_HDR = 0.090
H_SUB = 0.040

SHOW_ALL = {"T1 site", "Pru loops"}
SUBFEAT = {}

LAB = {}
for k, v in lab_extra.items():
    LAB.setdefault(k, v)

DOM_OVERRIDE = {
    "rpn-1":  [("NTD", 44, 340), ("toroid", 345, 632),
               ("toroid", 716, 868), ("CTD", 919, 972)],
    "rpn-13": [("PRU", 13, 131), ("DEUBAD", 239, 346)],
    "rad-23": [("UBL", 3, 80), ("UBA", 127, 167), ("UBA", 270, 320)],
    "daf-21": [("NTD", 2, 224), ("", 225, 243, "#6b6b6b"), ("MD", 244, 497),
               ("", 498, 526, "#6b6b6b"), ("CTD", 527, 702)],
}

for _t in [d for v in DOM_OVERRIDE.values() for d in v]:
    LAB[f"CUR:{_t[0]}"] = _t[0]

def _ov(r1, r2):
    lo = max(r1["start"], r2["start"]); hi = min(r1["end"], r2["end"])
    span = min(r1["end"]-r1["start"], r2["end"]-r2["start"])
    return (hi-lo)/span if span > 0 else 0

def dedupe(recs, thr=0.60):
    keep, drop = [], []
    for r in sorted(recs, key=lambda x: x["end"]-x["start"], reverse=True):
        if any(_ov(r, k) >= thr for k in keep):
            drop.append(r)
        else:
            keep.append(r)
    return keep, drop

def pack(recs):
    rows = []
    for r in sorted(recs, key=lambda x: x["start"]):
        placed = False
        for row in rows:
            if r["start"] >= row[-1]["end"] + 1:
                row.append(r); placed = True; break
        if not placed:
            rows.append([r])
    return rows

def dom_layout(g, ipw):
    """InterPro type=='domain' only (no repeats, superfamilies, conserved
    sites), except for subunits with a curated override."""
    if g in DOM_OVERRIDE:
        recs = [dict(subunit=g, ipr=f"CUR:{t[0]}", name=t[0], type="domain",
                     start=t[1], end=t[2], fc=(t[3] if len(t) > 3 else None))
                for t in DOM_OVERRIDE[g]]
        return [], pack(recs), SUBFEAT.get(g, []), []
    d = ipw[ipw.subunit == g]
    dmk, dmd = dedupe(d[d.type == "domain"].to_dict("records"))
    return [], pack(dmk), SUBFEAT.get(g, []), dmd

def dom_h(sf, dm, st):
    return (len(sf) * H_SF + (G_TIER if sf and dm else 0) + len(dm) * H_DOM
            + (H_SUB if st else 0.0))

def block_h(g, ipw, n_tks):
    sf, dm, st, _ = dom_layout(g, ipw)
    return H_PEP + G_SUB + n_tks * H_TRK + G_SUB + dom_h(sf, dm, st)

def put_label(ax, lb, r, row, Lp, w_in, ycen, fs, col, alt="0.30"):
    a, b = r["start"], r["end"]
    box = (b - a) / Lp * w_in
    fig = ax.figure

    def w_in_of(text, f):
        t = ax.text(0, 0, text, fontsize=f, alpha=0)
        try:
            fig.canvas.draw()
        except Exception:
            pass
        bb = t.get_window_extent(renderer=fig.canvas.get_renderer())
        t.remove()
        return bb.width / fig.dpi

    for f in (fs, fs - 0.4, fs - 0.8, fs - 1.0):
        if w_in_of(lb, f) <= box * 0.82:
            ax.text((a + b) / 2, ycen, lb, fontsize=f, ha="center", va="center",
                    color=col, zorder=5); return
    nxt = min([q["start"] for q in row if q["start"] > b], default=None)
    room = (nxt - b) / Lp * w_in * 0.9 if nxt else 0.34
    if w_in_of(lb, fs - 0.5) <= room:
        ax.text(b + 0.008 * Lp, ycen, lb, fontsize=fs - 0.5, ha="left", va="center",
                color=alt, zorder=5, clip_on=False)


def draw(fig, g, x0, ytop, w, tks, ipw, S, peps_final, covered, lengths, FH, FW,
         tlab=5.6, glab_dx=1.02, glab_fs=6.6, dlab_fs=4.4, axlab_fs=4.6,
         ylab=None, ylab_dx=0.22, ytk=False, xlab=None, xlab_h=0.11):
    """ytop = top edge of block in inches from figure bottom"""
    Lp = lengths[g]
    sf, dm, st, _drop = dom_layout(g, ipw)
    hd = dom_h(sf, dm, st)
    ax_ = lambda yin, hin: fig.add_axes([x0 / FW, yin / FH, w / FW, hin / FH])

    yP = ytop - H_PEP
    yI = yP - G_SUB - len(tks) * H_TRK
    yD = yI - G_SUB - hd
    axP, axD = ax_(yP, H_PEP), ax_(yD, hd)
    axD.set_ylim(0, hd); axD.set_yticks([])
    axI = ax_(yI, len(tks) * H_TRK) if tks else None

    pg = peps_final[peps_final.subunit == g]
    axP.axhline(0, color="0.4", lw=0.5, zorder=2)
    for _, r in pg.iterrows():
        axP.fill_between([r["start"] - 0.5, r["end"] + 0.5], 0,
                         np.clip(r["value"], -1.75, 1.75),
                         color=PU if r["value"] > 0 else CY, lw=0, zorder=3)
    for yv in (-1, 1):
        axP.axhline(yv, color="0.55", lw=0.6, ls=(0, (3, 2)), zorder=4)
    axP.set_xlim(1, Lp); axP.set_ylim(-1.8, 1.8)
    axP.set_xticks([]); axP.set_yticks([-1, 0, 1])
    axP.set_yticklabels(["\u22121", "0", "1"] if ytk else [], fontsize=axlab_fs)
    if ylab:
        fig.text((x0 - ylab_dx) / FW, (yP + H_PEP / 2) / FH, ylab, fontsize=axlab_fs,
                 rotation=90, va="center", ha="center", linespacing=1.15)
    axP.tick_params(axis="y", length=2, pad=1)

    n = len(tks); sg = S[S.subunit == g]
    for j in range(1, n if tks else 0):
        axI.axhline(j, color="0.80", lw=0.35, ls=(0, (1.2, 1.2)), zorder=1)
    for j, tr in enumerate(tks if tks else []):
        yv = n - 1 - j
        res = sorted(set(sg[sg.track == tr].residue.astype(int)))
        if not res:
            axI.add_patch(mpl.patches.Rectangle((1, yv + 0.12), Lp - 1, 0.76,
                          facecolor="none", edgecolor="#efefef", lw=0.3))
            axI.text(1.012, yv + 0.5, "n.d.", transform=axI.get_yaxis_transform(),
                     va="center", fontsize=tlab - 1.2, color="0.62")
            continue
        hit, cc = set(), "0.45"
        for wr in res:
            drawn = wr in covered.get(g, set())
            col, z = (NS, 4)
            for _, r in pg.iterrows():
                if r["start"] <= wr <= r["end"]:
                    col, z = (PU if r["value"] > 0 else CY), 6
                    hit.add(wr); cc = col; drawn = True
            if not drawn and tr not in SHOW_ALL:
                continue
            axI.add_patch(mpl.patches.Rectangle((wr - 1.6, yv + .14), 3.2, .72,
                          facecolor=col, lw=0, zorder=z))
        axI.text(1.012, yv + 0.5, f"{len(hit)}/{len(res)}",
                 transform=axI.get_yaxis_transform(),
                 va="center", fontsize=tlab - 1.2, color=cc if hit else "0.62")
    if tks:
        axI.set_xlim(1, Lp); axI.set_ylim(0, n); axI.set_xticks([])
        axI.set_yticks([n - 1 - j + .5 for j in range(n)])
        axI.set_yticklabels(tks, fontsize=tlab)
        axI.tick_params(axis="y", length=0, pad=1)

    cur = hd
    if dm:
        axD.add_patch(mpl.patches.Rectangle((1, hd - len(dm) * H_DOM + .007), Lp - 1,
                      len(dm) * H_DOM - .014, facecolor="#e6e6e6", lw=0, zorder=1))
    for row in sf:
        pass
    for row in dm:
        cur -= H_DOM
        for r in row:
            fc = r.get("fc") or (REP_F if r["type"] == "repeat" else DOM_F)
            axD.add_patch(mpl.patches.Rectangle((r["start"], cur + .007),
                          r["end"] - r["start"], H_DOM - .014, facecolor=fc,
                          edgecolor="white", lw=.4, zorder=3))
            lb = LAB.get(r["ipr"], "")
            if lb: put_label(axD, lb, r, row, Lp, w, cur + H_DOM / 2, dlab_fs, "white", "0.30")
    if st:
        slab, rngs = st
        cur -= H_SUB
        yc = cur + H_SUB / 2 + 0.006
        for a, b in rngs:
            axD.plot([a, max(b, a + 2)], [yc, yc], color="0.15", lw=1.0,
                     ls=(0, (1.2, 1.0)), solid_capstyle="butt", zorder=3)
        axD.text(max(r[1] for r in rngs) + 0.012 * Lp, yc - 0.004, slab,
                 fontsize=4.2, ha="left", va="center", color="0.15", zorder=4)

    stp = 100 if Lp <= 600 else 200
    tk = [1] + list(range(stp, Lp, stp)) + [Lp]
    if len(tk) > 2 and (tk[-1] - tk[-2]) < .09 * Lp:
        tk = tk[:-2] + [tk[-1]]
    axD.set_xticks(tk)
    axD.tick_params(axis="x", labelsize=axlab_fs, pad=1, length=2)

    for s in ("top", "right"): axP.spines[s].set_visible(False)
    if tks:
        for s in ("top", "right", "bottom", "left"): axI.spines[s].set_visible(False)
    for s in ("top", "right", "left"): axD.spines[s].set_visible(False)

    if glab_fs:
        fig.text((x0 - glab_dx) / FW, (yP + H_PEP / 2) / FH, g, fontsize=glab_fs,
                 fontweight="bold", va="center", ha="left")
    if xlab:
        fig.text((x0 + w / 2) / FW, (yD - H_AX - 0.005) / FH, xlab,
                 fontsize=axlab_fs, ha="center", va="top")
        return yD - H_AX - xlab_h
    return yD - H_AX


# Render HSP90 panel
SHOW_ALL = set(SHOW_ALL) | set(ORD90)
H_AX = 0.075
DOM_OVERRIDE["daf-21"] = [("NTD", 2, 224, "#8c8c8c"), ("", 225, 243, "#6b6b6b"), ("MD", 244, 497, "#8c8c8c"), ("", 498, 526, "#6b6b6b"), ("CTD", 527, 702, "#8c8c8c")]
code = '''"""DAF-21/HSP90 site-track panel, 2.00 in wide, 5 pt Arial - same format as
the RPN-1/RPN-13/RAD-23 receptor panel."""
plt.close("all")
FS = 5.0
FW = 2.00
X0, W = 0.62, 1.02
YLAB = "PK accessibility\\nlog$_2$(d9/d1)"
XLAB_H, H_LEG, H_TOP = 0.13, 0.12, 0.15

FH = block_h("daf-21", ipw, len(ORD3)) + XLAB_H + H_TOP + H_LEG + H_AX
TOP = FH - H_TOP
mpl.rcParams["svg.fonttype"] = "none"
mpl.rcParams["font.family"] = "Arial"
mpl.rcParams["mathtext.fontset"] = "custom"
mpl.rcParams["mathtext.rm"] = "Arial"
mpl.rcParams["mathtext.it"] = "Arial:italic"
mpl.rcParams["mathtext.bf"] = "Arial:bold"
fig = plt.figure(figsize=(FW, FH), dpi=300)

y = draw(fig, "daf-21", X0, TOP, W, ORD3, ipw, S90, peps90, covered, lengths, FH, FW,
         tlab=FS, glab_fs=0, dlab_fs=FS, axlab_fs=FS, ylab=None, ytk=True,
         xlab="DAF-21/HSP90 residue (" + r"$\\it{C.\\ elegans}$" + ")", xlab_h=XLAB_H)

fig.text(0.10 / FW, (TOP - H_PEP / 2) / FH, YLAB, fontsize=FS, rotation=90,
         va="center", ha="center", linespacing=1.15)
fig.text((X0 + W + 0.03) / FW, (TOP + 0.015) / FH, "sites passing\\n2-fold",
         fontsize=FS - 1.0, color="0.45", va="bottom", ha="left", linespacing=1.2)

hand = [mpl.patches.Patch(facecolor=PU, label="> 2-fold protected"),
        mpl.patches.Patch(facecolor=NS, label="not significant")]
fig.legend(handles=hand, loc="lower left", bbox_to_anchor=(0.015, 0.004), ncol=2,
           fontsize=FS, frameon=False, handlelength=1.0, handleheight=0.85,
           columnspacing=0.8, borderpad=0)

fig.savefig("Fig_HSP90_sites_3trk_2in.png", dpi=600, facecolor="white")
fig.savefig("Fig_HSP90_sites_3trk_2in.svg", format="svg", facecolor="white")
print("panel", FW, "x", round(FH, 3), "in | bottom", round(y, 3))
'''
exec(code, globals())