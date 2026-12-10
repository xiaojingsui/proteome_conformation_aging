"""Multi-subunit grid sheets (CCT / proteasome) for each visualisation option.
GRID = [(col_index, module_header, module_sub or None, [genes])]; columns at x0 = 0.78 + 3.0*i
"""
import textwrap
import matplotlib as mpl
import matplotlib.pyplot as plt

XL_H = 0.20          # residue-axis title under a column
H_MOD = 0.30         # module header band
G_BLK_ = 0.10
G_GRP_ = 0.08


def grid_sheet(opt, GRID, fname, ncol, title, xlab, note=None, OUT="q35_panels", FS=5.0,
               legend_col=None, note_w=None):
    plt.close("all"); rc_arial(FS)
    FW = 0.02 + 3.0 * ncol - 0.2
    W = W_SINGLE
    colx = [0.78 + 3.0 * i for i in range(ncol)]
    # column heights
    colh = [0.0] * ncol
    for c, mod, sub, gs in GRID:
        colh[c] += H_MOD + (0.10 if sub else 0) + G_GRP_ + 0.02
        for g in gs:
            colh[c] += block_height(g, opt) + G_BLK_
    for c in range(ncol): colh[c] += XL_H
    lc = legend_col if legend_col is not None else min(range(ncol), key=lambda i: colh[i])
    LEGH = (1.0 if opt == "overlay" else 0.45) + (1.1 if note else 0)
    H_TOP = 0.34
    FH = H_TOP + max(max(colh), colh[lc] + LEGH) + 0.12
    fig = plt.figure(figsize=(FW, FH), dpi=300)
    fig.text(0.14 / FW, (FH - 0.08) / FH, title, fontsize=FS + 1.4, fontweight="bold", va="top", ha="left")
    y = [FH - H_TOP] * ncol
    first = [True] * ncol
    cnt = []
    for c, mod, sub, gs in GRID:
        x0 = colx[c]; gx = x0 - 0.64
        fig.text(gx / FW, (y[c] - 0.02) / FH, mod, fontsize=FS + 0.4, fontweight="bold",
                 style="italic", va="top", ha="left", color="0.12")
        if sub:
            fig.text(gx / FW, (y[c] - 0.13) / FH, sub, fontsize=FS - 0.2, va="top", ha="left", color="0.42")
        y[c] -= H_MOD + (0.10 if sub else 0)
        if first[c]:
            fig.text((x0 + W + 0.035) / FW, (y[c] + 0.02) / FH, HDR[opt], fontsize=FS - 0.6,
                     color="0.45", va="bottom", ha="left", linespacing=1.25)
            y[c] -= 0.02
        ytop_grp = y[c]
        for g in gs:
            yb = draw(fig, g, opt, x0, y[c], W, FW, FH, first=first[c], gx=gx, counts_out=cnt)
            first[c] = False
            y[c] = yb - G_BLK_
        fig.add_artist(mpl.lines.Line2D([(gx - 0.03) / FW] * 2, [(y[c] + G_BLK_) / FH, ytop_grp / FH],
                                        color="0.35", lw=0.6, transform=fig.transFigure))
        y[c] -= G_GRP_
    for c in range(ncol):
        if any(cc == c for cc, *_ in GRID):
            italic_row(fig, (colx[c] + W / 2) / FW, (y[c] + G_GRP_ - 0.02) / FH,
                       [(xlab + " (", False), ("C. elegans", True), (")", False)], FS, FW)
    LX = colx[lc] - 0.64; LY = y[lc] + G_GRP_ - XL_H - 0.08
    legend(fig, opt, LX, LY, FW, FH, FS)
    if note:
        nw = note_w or 70
        NOTE = "\n".join(textwrap.wrap(note, width=nw, break_long_words=False))
        fig.text(LX / FW, (LY - LEGH + (1.1 if note else 0) + 0.0 - 0.02) / FH if False else (LY - (0.95 if opt == "overlay" else 0.42)) / FH,
                 NOTE, fontsize=FS - 0.6, va="top", color="0.25", linespacing=1.4,
                 fontfamily="Arial Unicode MS")
    fig.savefig(f"{OUT}/{fname}.png", dpi=600, facecolor="white")
    fig.savefig(f"{OUT}/{fname}.svg", format="svg", facecolor="white")
    return fig, cnt, (FW, FH)
