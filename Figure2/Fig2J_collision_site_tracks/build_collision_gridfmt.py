"""Collided-ribosome interface subunits in the CCT / proteasome Panel-D grid format.

Only subunits with >=1 peptide changed >=2-fold at FDR < 0.05 are drawn, in
composite-rank order, column 1 then column 2. One `grid_block` per subunit:
accessibility strip (data-driven y range, per-strip tick numbers, two-line
Log2 label), two collision tracks with hit/total, InterPro domain bar + axis.

Expects in the interactive namespace: pep, W1, W2, DOMSEL, LENW, uni_of, RANKOF, panel_genes,
grid_block, block_h, rc_arial, italic_row, residue_class, text_collisions,
C_T1, C_EX, C_NS, DOM_G.
"""
import textwrap
import numpy as np, pandas as pd, matplotlib as mpl, matplotlib.pyplot as plt

plt.close("all")
FS, FW = 5.0, 5.6
UNIT, SIG, G1 = 0.08, 1.0, 0.06
W_SINGLE = 0.80 * (2.8 - 0.90 - 0.44)
COL = {"L": (0.78, W_SINGLE), "R": (3.78, W_SINGLE)}
G_BLK, H_HDR, H_TITLE = 0.075, 0.36, 0.10
T1_LAB, T2_LAB, T3_LAB = "Collision interface", "Collision-occluded", "Sensor docking"

# ---- subunits: only those with a >=2-fold, FDR<0.05 peptide, in rank order --
def peps_of(g):
    d = pep[(pep.gene == g) & pep.sigfdr & (pep.protection.abs() >= SIG)]
    return pd.DataFrame({"start": d["Start position"].astype(int).values,
                         "end": d["End position"].astype(int).values,
                         "value": d["protection"].astype(float).values})

genes = [g for g in sorted(panel_genes, key=RANKOF.get) if len(peps_of(g))]
dropped = [g for g in sorted(panel_genes, key=RANKOF.get) if g not in genes]
half = int(np.ceil(len(genes) / 2))
GRID = [("L", genes[:half]), ("R", genes[half:])]

def tracks_of(g):
    a = sorted(set(int(x) for x in W1[W1.worm_gene == g].worm_residue))
    b = sorted(set(int(x) for x in W2[W2.worm_gene == g].worm_residue))
    c = sorted(set(int(x) for x in W3[W3.worm_gene == g].worm_residue))
    return [(T2_LAB, b)]

def doms_of(g):
    segs, tier = DOMSEL[g]; L = LENW[g]; rows = []
    for s in segs:
        a, b = max(1, int(s["start"])), min(L, int(s["end"]))
        if b <= a: continue
        lab = s["name"]
        for pre in ("Large ribosomal subunit protein ", "Small ribosomal subunit protein ",
                    "Ribosomal protein "):
            if lab.startswith(pre): lab = lab[len(pre):]
        lab = lab.split(",", 1)[1].strip() if "," in lab else lab
        lab = (lab.replace(" domain", "").replace(" superfamily", "")
                  .replace("eukaryota", "euk.").replace("eukaryotic", "euk.")
                  .replace("K Homology", "KH"))
        if lab.lower() == uni_of[g].lower(): lab = lab + " domain" if tier == "domain" else ""
        if lab == "WD40 repeat": lab = "WD40"
        if tier == "family" and (b - a + 1) > 0.90 * L: lab = ""
        for row in rows:
            if all(b < x0 or a > x1 for _, x0, x1, _ in row):
                row.append((lab, a, b, DOM_G)); break
        else:
            rows.append([(lab, a, b, DOM_G)])
        if len(rows) == 2: break
    return rows or [[("", 1, L, DOM_G)]]

PEPS = {g: peps_of(g) for g in genes}
TRKD = {g: tracks_of(g) for g in genes}
DOMR = {g: doms_of(g) for g in genes}
YAX = {g: yaxis_auto(PEPS[g]) for g in genes}

def col_h(gs):
    return H_HDR + sum(block_h(len(TRKD[g]), PEPS[g], YAX[g][0], UNIT, n_dom=len(DOMR[g]), g1=G1) + G_BLK
                       for g in gs)

NOTE_RAW = (
    "Subunits are the collided-disome interface proteins ranked by a composite structural + functional score "
    "(buried surface, recurrence across three disome models, ZNF598 ubiquitination target, genetic requirement "
    "for collision sensing, sensor docking site), in rank order down column 1 then column 2. "
    "Strip: log\u2082 PK-accessibility change with age (day 9 vs day 1) per peptide passing FDR < 0.05 and 2-fold, "
    "one bar per peptide on a common scale (0.08 in per log\u2082 unit). Purple, less proteinase-K accessible with "
    "age; cyan, more accessible. Only subunits with a > 2-fold change are shown; "
    + ", ".join(uni_of[g] for g in dropped) + " (ranks "
    + ", ".join(str(RANKOF[g]) for g in dropped) + ") were measured but had none. "
    "Tracks, one residue per tick, transferred from the human structures to C. elegans by pairwise orthologue "
    "alignment. Collision-occluded: reachable by a 10 \u00c5 proteinase-K-sized probe from bulk solvent in the isolated 80S "
    "but not in the disome (ribosomal atoms only), in any of three collided-disome models (human 7QVP, human 9RPV, rabbit "
    "6HCM+6HCQ); this set contains the direct 40S-40S contact residues (\u0394SASA > 1 \u00c5\u00b2) except those already "
    "unreachable by the probe in the isolated 80S or lying at the contact rim. "
    "Every residue of a track is drawn whether or not a detected peptide covers it. Right of each track: track "
    "residues inside a 2-fold peptide / mapped track residues. Domain bar: InterPro at the most specific tier "
    "available (domain > repeat > homologous superfamily > family); unlabelled full-length boxes are family-level only.")
NOTE = "\n".join(textwrap.wrap(NOTE_RAW, width=186, break_long_words=False))
NOTE_H = 0.075 * (NOTE.count("\n") + 1) + 0.10
NOTE_GAP = 0.12
LEG_H = 0.40

FH = H_TITLE + max(col_h(gs) for _, gs in GRID) + 0.30 + LEG_H + NOTE_GAP + NOTE_H + 0.12
rc_arial(FS)
mpl.rcParams["svg.fonttype"] = "none"
fig = plt.figure(figsize=(FW, FH), dpi=300)

y = {"L": FH - H_TITLE, "R": FH - H_TITLE}
rows_out = []
for part, gs in GRID:
    x0, W = COL[part]; gx = x0 - 0.64
    h1 = "Collided-ribosome interface subunits" if part == "L" else " "
    h2 = ("composite rank %d\u2013%d" % (RANKOF[gs[0]], RANKOF[gs[-1]]))
    fig.text(gx / FW, (y[part] + 0.02) / FH, h1, fontsize=FS + 1.4, fontweight="bold", va="top", ha="left")
    fig.text(gx / FW, (y[part] - 0.11) / FH, h2, fontsize=FS, va="top", ha="left", color="0.42")
    fig.add_artist(mpl.lines.Line2D([gx / FW, (x0 + W + 0.42) / FW], [(y[part] - 0.20) / FH] * 2,
                                    color="0.35", lw=0.7, transform=fig.transFigure))
    y[part] -= H_HDR
    first = True
    for g in gs:
        pk = PEPS[g]; ylim, ytk = YAX[g]
        _n0 = len(fig.axes)
        yb = grid_block(fig, LENW[g], pk, TRKD[g], DOMR[g], x0, y[part], W, FW, FH,
                        gene=uni_of[g], gx=gx, FS=FS, sig=SIG, unit_in=UNIT, guides=False,
                        ylim=ylim, yticks=ytk, gene_fs=6.0, g1=G1,
                        hdr="sites passing\n2-fold" if first else None)
        _top = max(a.get_position().y1 for a in fig.axes[_n0:])
        fig.text(gx / FW, _top - (6.0 * 1.35 / 72) / FH, g, fontsize=FS, fontstyle="italic",
                 va="top", ha="left", color="0.25")
        for lab, res in TRKD[g]:
            hit = sum(1 for w in res if residue_class(w, pk, SIG) in ("t1", "ex"))
            rows_out.append(dict(column=part, subunit=uni_of[g], worm_gene=g, rank=RANKOF[g],
                                 length=LENW[g], track=lab, n_track_residues=len(res),
                                 n_in_2fold_peptide=hit if res else None,
                                 label=f"{hit}/{len(res)}" if res else "n.d.",
                                 n_2fold_peptides=len(pk)))
        first = False
        y[part] = yb - G_BLK

for part, gs in GRID:
    x0, W = COL[part]
    italic_row(fig, (x0 + W / 2) / FW, (y[part] - 0.02) / FH,
               [("Subunit residue (", False), ("C. elegans", True), (")", False)], FS, FW)

LX = COL["R"][0] - 0.45
LY = min(y.values()) - 0.30
hs = [mpl.patches.Patch(color=C_T1), mpl.patches.Patch(color=C_EX), mpl.patches.Patch(color=C_NS)]
fig.legend(handles=hs, labels=["> 2-fold less PK-accessible with age",
                               "> 2-fold more PK-accessible with age",
                               "not significant or not detected"],
           loc="upper left", bbox_to_anchor=(LX / FW, LY / FH), ncol=1, fontsize=FS, frameon=False,
           handlelength=1.1, handleheight=0.75, labelspacing=0.45, handletextpad=0.5,
           borderaxespad=0.0, borderpad=0.0)
fig.text((COL["L"][0] - 0.64) / FW, (NOTE_H + 0.12) / FH, NOTE, fontsize=FS - 0.6, va="top",
         color="0.25", linespacing=1.45, fontfamily="Arial Unicode MS")

coll = text_collisions(fig)
fig.savefig("Fig_Ribo_collision_tracks_gridfmt.png", dpi=600, facecolor="white")
fig.savefig("Fig_Ribo_collision_tracks_gridfmt.svg", format="svg", facecolor="white")
cnt = pd.DataFrame(rows_out)
cnt.to_csv("Ribo_collision_gridfmt_track_counts.csv", index=False)
print("figure %.2f x %.2f in | L bottom %.2f | R bottom %.2f | collisions: %s" % (FW, FH, y["L"], y["R"], coll))
print("drawn:", [uni_of[g] for g in genes], "| dropped:", [uni_of[g] for g in dropped])
