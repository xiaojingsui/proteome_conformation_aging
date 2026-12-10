"""Collision-track panels for the top-ranked disome interface subunits.

Two site tracks per protein, both transferred to C. elegans by per-subunit alignment:
  1. collision interface  - residue buries surface on disome formation
                            (dSASA > 1 A^2, 1.4 A probe, Levy 2010 / PDBePISA convention),
                            union over 7QVP, 9RPV and 6HCM/6HCQ
  2. occluded on collision - reachable by a 10 A protease-sized probe from bulk solvent
                            in the isolated 80S but not in the disome; interface residues
                            removed so the two tracks are disjoint

Expects in the interactive namespace: pep, W1, W2, R, dom, cnt, LENW, uni_of, panel_genes,
panel_block, block_h, rc_arial, and the lip_site_track_panel colour constants.
"""
import numpy as np, pandas as pd, matplotlib as mpl, matplotlib.pyplot as plt

FS, FW = 5.0, 6.3
UNIT = 0.08
W_PLOT = 0.80 * (2.8 - 0.90 - 0.44)
COLX = (1.42, 4.45)
G_BLK, H_TITLE = 0.085, 0.34
T1_LAB = "collision interface"
T2_LAB = "occluded on collision"
DOM_G = lip_site_track_panel__DOM_G
C_T1, C_EX, C_NS = (lip_site_track_panel__C_T1, lip_site_track_panel__C_EX,
                    lip_site_track_panel__C_NS)


def peps_of(g):
    d = pep[(pep.gene == g) & pep.sigfdr & (pep.protection.abs() >= 1.0)]
    return pd.DataFrame({"start": d["Start position"].astype(int),
                         "end": d["End position"].astype(int),
                         "value": d["protection"].astype(float)})


def tracks_of(g):
    a = sorted(set(int(x) for x in W1[W1.worm_gene == g].worm_residue))
    b = sorted(set(int(x) for x in W2[W2.worm_gene == g].worm_residue))
    return [(T1_LAB, a), (T2_LAB, b)]


def doms_of(g):
    segs, tier = DOMSEL[g]
    L = LENW[g]
    rows = []
    for s in segs:
        a, b = max(1, int(s["start"])), min(L, int(s["end"]))
        if b <= a:
            continue
        lab = s["name"]
        for pre in ("Large ribosomal subunit protein ", "Small ribosomal subunit protein ",
                    "Ribosomal protein "):
            if lab.startswith(pre):
                lab = lab[len(pre):]
        lab = lab.split(",", 1)[1].strip() if "," in lab else lab
        lab = (lab.replace(" domain", "").replace(" superfamily", "")
                  .replace("eukaryota", "euk.").replace("eukaryotic", "euk.")
                  .replace("K Homology", "KH"))
        if lab.lower() == uni_of[g].lower():
            lab = ""                      # box label identical to the subunit name: redundant
        if tier == "family" and (b - a + 1) > 0.90 * L:
            lab = ""                      # whole-chain family box carries no sub-chain information
        for row in rows:
            if all(b < x0 or a > x1 for _, x0, x1, _ in row):
                row.append((lab, a, b, DOM_G))
                break
        else:
            rows.append([(lab, a, b, DOM_G)])
        if len(rows) == 2:
            break
    return rows or [[("", 1, L, DOM_G)]]


def build(genes, title, fname, note=None, ncol=2, ylim=(-2.80, 3.20), ytk=(2, 0, -2)):
    TRKS = {g: tracks_of(g) for g in genes}
    PEPS = {g: peps_of(g) for g in genes}
    DOMR = {g: doms_of(g) for g in genes}
    cols = [list(a) for a in np.array_split(np.array(genes, dtype=object), ncol)]
    col_h = lambda gs: sum(block_h(len(TRKS[g]), PEPS[g], ylim, UNIT, n_dom=len(DOMR[g])) + G_BLK
                           for g in gs)
    foot = (0.42 + 0.30 + 0.075 * (note.count("\n") + 1)) if note else 0.42
    FH = H_TITLE + max(col_h(c) for c in cols) + foot
    rc_arial(FS)
    mpl.rcParams["svg.fonttype"] = "none"
    fig = plt.figure(figsize=(FW, FH), dpi=300)
    fig.text(COLX[0] / FW, (FH - 0.12) / FH, title, fontsize=FS + 1.6,
             fontweight="bold", ha="left", va="top")
    for ci, gs in enumerate(cols):
        y = FH - H_TITLE
        for k, g in enumerate(gs):
            y = panel_block(fig, LENW[g], PEPS[g], TRKS[g], DOMR[g], COLX[ci], y,
                            W_PLOT, FW, FH, FS=FS, sig=1.0, guides=True,
                            yticks=list(ytk), ylim=ylim, unit_in=UNIT,
                            ylabel=(k == 0), ytk=(k == 0), gene=uni_of[g],
                            hdr="residues in a\nchanged peptide" if k == 0 else None)
            y -= G_BLK
    handles = [mpl.patches.Patch(facecolor=C_T1, label="less PK-accessible with age (\u22652-fold, FDR < 0.05)"),
               mpl.patches.Patch(facecolor=C_EX, label="more PK-accessible with age (\u22652-fold, FDR < 0.05)"),
               mpl.patches.Patch(facecolor=C_NS, label="track residue not in a changed peptide")]
    fig.legend(handles=handles, loc="lower left",
               bbox_to_anchor=(COLX[0] / FW, ((foot - 0.36) if note else 0.04) / FH),
               ncol=2, fontsize=FS - 0.4, frameon=False, handlelength=1.1,
               handleheight=0.9, labelspacing=0.4, columnspacing=1.2)
    if note:
        fig.text(COLX[0] / FW, (foot - 0.50) / FH, note, fontsize=FS - 0.6, va="top",
                 color="0.25", linespacing=1.35)
    fig.savefig(fname + ".png", dpi=600, transparent=True)
    fig.savefig(fname + ".svg", format="svg", transparent=True)
    return fig, FH
