"""Four ways to show the WT d9 / Q35 d9 LiP changes in the site-track house format.

Needs (built interactively beforehand): P (peptide table, three comparisons), TRK, DOM, LEN,
and q35_track_blocks.py loaded (mblock, mblock_h, yaxis_multi, Q35_GREEN, WT_GREY, PALE).

Options
  paired  : strips WT d9/WT d1 and Q35 d9/WT d1; tracks with two sub-rows (WT, Q35)
  overlay : one strip, filled = Q35 d9/WT d1, outline = WT d9/WT d1; tracks coloured by Q35,
            pale = changed in WT only, black over-line = new in Q35; counts WT->Q35
  direct  : one strip, Q35 d9 vs WT d9; tracks by the direct contrast
  three   : all three comparisons as strips; tracks with three sub-rows
"""
import pandas as pd
import numpy as np
import matplotlib as mpl

TAGS = ["wtd9_vs_wtd1", "q35d9_vs_wtd1", "q35d9_vs_wtd9"]
SIG = 1.0
DIRECT_GREEN = "#00441b"


def pepset(gene, tag, union_with=None):
    """significant peptides (FDR<=0.05, >=2-fold) of one comparison; value = protection.
    union_with: list of tags -> return all peptides significant in ANY of them, with this
    comparison's value and a `sig` flag for this comparison."""
    q = P[P.gene == gene]
    if union_with:
        m = np.zeros(len(q), bool)
        for t in union_with: m |= q[f"sig_{t}"].values
        q = q[m]
    else:
        q = q[q[f"sig_{tag}"]]
    return pd.DataFrame({"start": q.start.values, "end": q.end.values,
                         "value": q[f"prot_{tag}"].values, "sig": q[f"sig_{tag}"].values})


def strips_for(gene, opt):
    W, Q, D = (pepset(gene, t) for t in TAGS)
    if opt == "paired":
        return ([dict(label="WT d9/WT d1", color=WT_GREY, peps=W),
                 dict(label="Q35 d9/WT d1", color=Q35_GREEN, peps=Q)],
                "multi", (W, Q), "Log\u2082")
    if opt == "overlay":
        U = ["wtd9_vs_wtd1", "q35d9_vs_wtd1"]
        return ([dict(label="Q35 d9/WT d1", color=Q35_GREEN,
                      peps=pepset(gene, "q35d9_vs_wtd1", U), ghost=pepset(gene, "wtd9_vs_wtd1", U))],
                "novelty", (W, Q), "Log\u2082")
    if opt == "direct":
        return ([dict(label="Q35 d9/WT d9", color=DIRECT_GREEN, peps=D)],
                "single", (D,), "Log\u2082")
    if opt == "three":
        return ([dict(label="WT d9/WT d1", color=WT_GREY, peps=W),
                 dict(label="Q35 d9/WT d1", color=Q35_GREEN, peps=Q),
                 dict(label="Q35 d9/WT d9", color=DIRECT_GREEN, peps=D)],
                "multi", (W, Q, D), "Log\u2082")
    raise ValueError(opt)


def block_height(gene, opt, ylim=None, g1=0.06):
    st, mode, cs, _ = strips_for(gene, opt)
    trk = [t for t in TRK[gene]]
    return mblock_h(st, len(trk), mode, k_sets=len(cs), ylim=ylim, g1=g1,
                    n_dom=len(DOM[gene]) if DOM[gene] and isinstance(DOM[gene][0], list) else 1)


HDR = {"paired": "sites passing 2-fold\nrows: WT d9 / Q35 d9",
       "overlay": "sites passing 2-fold\nWT d9 \u2192 Q35 d9",
       "direct": "sites passing\n2-fold",
       "three": "sites passing 2-fold, rows:\nWT d9 / Q35 d9 / Q35 vs WT"}


def draw(fig, gene, opt, x0, ytop, W, FW, FH, first=False, gx=None, FS=5.0, ylim=None,
         yticks=None, counts_out=None, gene_label=None, xlab=None):
    st, mode, cs, ylab = strips_for(gene, opt)
    hdr = HDR[opt] if first == "inblock" else None
    rec = []
    yb = mblock(fig, LEN[gene], st, TRK[gene], DOM[gene], x0, ytop, W, FW, FH, mode=mode,
                class_sets=cs, set_labels=["WT", "Q35", "direct"][:len(cs)], FS=FS, sig=SIG,
                gene=gene_label or gene.upper(), gx=gx, hdr=hdr, ylab=ylab, ylim=ylim,
                yticks=yticks, counts_out=rec, xlab=xlab)
    if counts_out is not None:
        for r in rec:
            r.update(gene=gene, option=opt); counts_out.append(r)
    return yb


def legend(fig, opt, x, y, FW, FH, FS=5.0, ncol=1):
    P_ = lambda **k: mpl.patches.Patch(**k)
    if opt == "overlay":
        hs = [P_(color=C_T1), P_(color=C_EX), P_(color="#dcdcdc"),
              P_(facecolor="none", edgecolor="0.1", lw=0.5),
              P_(facecolor="none", edgecolor="0.45", lw=0.45, ls=(0, (1.2, 0.9))),
              P_(color=PALE["t1"]),
              mpl.lines.Line2D([], [], color="0.05", lw=0.8)]
        lb = ["Q35 d9: > 2-fold less PK-accessible", "Q35 d9: > 2-fold more PK-accessible",
              "Q35 d9: below threshold", "WT d9 (outline): passes threshold",
              "WT d9 (outline): below threshold", "site changed in WT d9 only",
              "site newly changed in Q35 d9"]
    else:
        hs = [P_(color=C_T1), P_(color=C_EX), P_(color=C_NS)]
        lb = ["> 2-fold less PK-accessible", "> 2-fold more PK-accessible",
              "not significant or not detected"]
    fig.legend(handles=hs, labels=lb, loc="upper left", bbox_to_anchor=(x / FW, y / FH),
               ncol=ncol, fontsize=FS, frameon=False, handlelength=1.1, handleheight=0.75,
               labelspacing=0.40, handletextpad=0.5, borderaxespad=0.0, borderpad=0.0,
               columnspacing=1.2)
