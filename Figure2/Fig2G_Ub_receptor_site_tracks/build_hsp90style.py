"""Site-track panel in the DAF-21/HSP90 panel format.

Visual grammar: PK-accessibility strip, one row per annotated site set with
hit/total at the right, a segmented domain bar carrying the residue axis,
italic-species axis title, legend at the foot.  Sizes are in inches.

`panel_block` draws one protein into an existing figure at a given origin, so
the same grammar builds a single panel or a multi-protein grid.
`hsp90_style_panel` is the single-protein wrapper (figure sized to the block).
"""
import numpy as np, matplotlib as mpl, matplotlib.pyplot as plt

C_T1, C_EX, C_NS = "#7B3294", "#00aeef", "#b3b3b3"
DOM_G, LINK_G = "#b8b8b8", "#6b6b6b"

# fixed geometry, measured off the reference panel
H_TRK, H_DOM = 0.115, 0.070          # track row pitch, domain axis height (in)
G1, G2, H_TICK = 0.01, 0.012, 0.13   # strip/track, track/domain, residue ticks
TRK_BAR_PT, DOM_BAR_PT = 4.8282, 4.2768


def rc_arial(FS=5.0):
    """rcParams for the panel family: Arial, no mathtext slot left unpinned."""
    mpl.rcParams.update({
        "svg.fonttype": "none", "font.family": "Arial",
        "mathtext.fontset": "custom", "mathtext.rm": "Arial",
        "mathtext.it": "Arial:italic", "mathtext.bf": "Arial:bold",
        # under fontset='custom' the cal/sf/tt slots are resolved even when
        # unused, and 'cursive' has no normal-weight face on macOS
        "mathtext.cal": "Arial:italic", "mathtext.sf": "Arial",
        "mathtext.tt": "Arial",
        "font.size": FS, "axes.linewidth": 0.5,
        "xtick.major.width": 0.5, "ytick.major.width": 0.5,
        "xtick.major.size": 1.6, "ytick.major.size": 1.6,
        "pdf.fonttype": 42, "ps.fonttype": 42})


def strip_h(peps, ylim=None, unit_in=0.08):
    """strip height in inches at unit_in per log2 unit"""
    lo, hi = ylim or sym_lim(peps)
    return unit_in * (hi - lo)


G_TIER = 0.012                       # gap between stacked domain bars


def block_h(n_tracks, peps, ylim=None, unit_in=0.08, ticks=True, n_dom=1):
    """height in inches of one protein block (strip -> residue tick labels)"""
    return (strip_h(peps, ylim, unit_in)
            + (G1 + n_tracks * H_TRK if n_tracks else 0)
            + (G2 if n_tracks else G2 + 0.05)
            + n_dom * H_DOM + (n_dom - 1) * G_TIER + (H_TICK if ticks else 0))


def sym_lim(peps):
    l = max(2.15, np.ceil(peps.value.abs().max() * 10) / 10 + 0.2)
    return -l, l


def residue_class(w, peps, sig):
    """class of a site residue from the peptide covering it"""
    hit = peps[(peps.start <= w) & (peps.end >= w)]
    if len(hit):
        v = hit.value.iloc[hit.value.abs().values.argmax()]
        if v > sig: return "t1"
        if v < -sig: return "ex"
    return "ns"


def italic_row(fig, xc, y, parts, FS, FW):
    """roman/italic/roman pieces as separate editable texts, centred at xc"""
    r_ = fig.canvas.get_renderer()
    ts = [fig.text(0, y, txt, fontsize=FS, ha="left", va="top",
                   style=("italic" if it else "normal")) for txt, it in parts]
    ws = [t.get_window_extent(r_).width / (FW * fig.dpi) for t in ts]
    kern = (0.5 / 72) / FW          # italic extents carry ~0.5 pt side bearing
    x = xc - (sum(ws) - 2 * kern) / 2
    for i, (t, wf) in enumerate(zip(ts, ws)):
        t.set_x(x); x += wf - (kern if i < len(ts) - 1 else 0)


def panel_block(fig, Lp, peps, tracks, domains, x0, ytop, W, FW, FH,
                FS=5.0, sig=1.0, xstep=None, dom_lab_min=0.85, dlab_fs=4.4,
                trk_bar_pt=4.8282, dom_bar_pt=4.2768, sep=False,
                guides=True, yticks=None, ylim=None, unit_in=0.08,
                ylabel=True, ytk=True, counts=True, hdr=None, gene=None,
                xlab=None, ticks=True, nd="n.d."):
    """Draw one protein at (x0, ytop) in inches; returns the bottom y in inches.

    Lp        chain length; peps DataFrame[start, end, value] (plotted protection)
    tracks    [(label, [residues])] top to bottom; an empty residue list draws
              the row label with `nd` in the right gutter
    domains   [(label, start, end, facecolor)]; '' label = unlabelled segment.
              A list of such lists stacks one domain bar per row, for proteins
              whose annotated domains overlap (e.g. TPR and PCI in RPN-3).
    """
    rows = domains if domains and isinstance(domains[0], list) else [domains]
    lo, hi = ylim or sym_lim(peps)
    H_STRIP = unit_in * (hi - lo)
    n = len(tracks)
    ax_ = lambda yin, hin: fig.add_axes([x0 / FW, yin / FH, W / FW, hin / FH])

    yS = ytop - H_STRIP
    yI = yS - G1 - n * H_TRK if n else yS
    nd_rows = len(rows)
    yD = (yI - (G2 if n else G2 + 0.05)
          - nd_rows * H_DOM - (nd_rows - 1) * G_TIER)

    # ---- PK-accessibility strip -----------------------------------------
    axP = ax_(yS, H_STRIP)
    axP.axhline(0, color="0.35", lw=0.4)
    for r in peps.itertuples():
        col = C_T1 if r.value > sig else (C_EX if r.value < -sig else C_NS)
        axP.fill_between([r.start - 0.5, r.end + 0.5], 0, [r.value] * 2,
                         color=col, lw=0, zorder=3)
    if guides:
        for gv in (sig, -sig):
            axP.axhline(gv, color="0.45", lw=0.6, ls=(0, (3, 2)), zorder=4)
    axP.set_xlim(1, Lp); axP.set_ylim(lo, hi)
    axP.set_xticks([])
    axP.set_yticks(yticks or [-2, -1, 0, 1, 2])
    if ytk:
        axP.tick_params(axis="y", pad=1, labelsize=FS)
    else:
        axP.set_yticklabels([]); axP.tick_params(axis="y", length=1.0, pad=1)
    if ylabel:
        # plain text, not mathtext: mathtext exports one <tspan> per glyph.
        # Arial has no U+2082, so the subscript comes from Arial Unicode MS.
        fig.text((x0 - 0.77) / FW, (yS + H_STRIP / 2) / FH,
                 "PK accessibility\nlog\u2082(d9/d1)", fontsize=FS, rotation=90,
                 va="center", ha="center", linespacing=1.15,
                 fontfamily="Arial Unicode MS")
    for s in ("top", "right", "bottom"): axP.spines[s].set_visible(False)

    # ---- site tracks -----------------------------------------------------
    MW = max(2.0, Lp / 165)
    if n:
        axI = ax_(yI, n * H_TRK)
        for i, (lab, res) in enumerate(tracks):
            yv = n - 1 - i
            for c_, col, z in (("ns", C_NS, 3), ("ex", C_EX, 4), ("t1", C_T1, 5)):
                sel = [w for w in res if residue_class(w, peps, sig) == c_]
                if sel:
                    # axI spans n+0.1 units over n*H_TRK in, so one row unit is
                    # n*H_TRK/(n+0.1) in - scale the bar by that, not H_TRK
                    bh = (trk_bar_pt / 72) * (n + 0.1) / (n * H_TRK)
                    axI.bar(sel, bh, bottom=yv - bh / 2, width=MW, color=col,
                            lw=0, zorder=z)
            if i and sep:
                axI.axhline(yv + 0.5, color="0.78", lw=0.4, ls=(0, (2, 2)), zorder=2)
        axI.set_xlim(1, Lp); axI.set_ylim(-0.55, n - 0.45)
        axI.set_yticks(range(n))
        axI.set_yticklabels([t[0] for t in tracks][::-1], fontsize=FS)
        axI.set_xticks([]); axI.tick_params(axis="y", length=0, pad=1)
        for s in ("top", "right", "left", "bottom"): axI.spines[s].set_visible(False)

    # ---- domain bar + residue axis --------------------------------------
    dbh = (dom_bar_pt / 72) / H_DOM
    axDs = []
    for j, row in enumerate(rows):
        yj = yD + (nd_rows - 1 - j) * (H_DOM + G_TIER)
        axj = ax_(yj, H_DOM)
        axj.add_patch(mpl.patches.Rectangle((1, 0.5 - dbh / 2), Lp - 1, dbh,
                      facecolor="#e6e6e6", lw=0, zorder=1))
        axj.set_xlim(1, Lp); axj.set_ylim(0, 1); axj.set_yticks([]); axj.set_xticks([])
        for s_ in ("top", "right", "left", "bottom"): axj.spines[s_].set_visible(False)
        axDs.append(axj)
    axD = axDs[-1]                       # the bottom bar carries the residue axis
    for j, row in enumerate(rows):
      axj = axDs[j]
      for lab, a, b, fc in row:
        axj.add_patch(mpl.patches.Rectangle((a, 0.5 - dbh / 2), b - a, dbh,
                      facecolor=fc, edgecolor="none", zorder=3))
        if lab:
            # keep the label only if the rendered glyphs fit inside the box:
            # a character-count estimate mis-sizes caps-heavy labels
            box = (b - a) / Lp * W
            tx = axj.text((a + b) / 2, 0.50, lab, ha="center", va="center",
                          color="white", zorder=4)
            fig.canvas.draw()
            for fs_try in (dlab_fs, dlab_fs - 0.4):
                tx.set_fontsize(fs_try)
                fig.canvas.draw()
                if tx.get_window_extent(fig.canvas.get_renderer()).width / fig.dpi \
                        <= dom_lab_min * box:
                    break
            else:
                tx.remove()
    step = xstep or (100 if Lp <= 700 else 200)
    tk = [1] + list(range(step, Lp, step)) + [Lp]
    if len(tk) > 2 and (tk[-1] - tk[-2]) < 0.11 * Lp: tk = tk[:-2] + [tk[-1]]
    axD.set_xticks(tk if ticks else [])
    axD.tick_params(axis="x", labelsize=FS, pad=1)
    axD.spines["bottom"].set_visible(True)

    # ---- gene name, counts, gutter header, axis title -------------------
    if gene:
        fig.text((x0 - 0.175) / FW, (yS + H_STRIP / 2) / FH, gene, fontsize=FS,
                 fontweight="bold", va="center", ha="right")
    if counts:
        for i, (lab, res) in enumerate(tracks):
            hit = sum(1 for w in res if residue_class(w, peps, sig) in ("t1", "ex"))
            fig.text((x0 + W + 0.035) / FW, (yI + (n - 0.5 - i) * H_TRK) / FH,
                     f"{hit}/{len(res)}" if res else nd, fontsize=FS,
                     va="center", ha="left",
                     color=(C_T1 if hit else "0.5") if res else "0.5")
    if hdr and n:
        fig.text((x0 + W + 0.035) / FW, (yS + H_STRIP + 0.01) / FH, hdr,
                 fontsize=FS - 0.8, color="0.45", va="bottom", ha="left",
                 linespacing=1.15)
    if xlab:
        italic_row(fig, (x0 + W / 2) / FW, (yD - H_TICK) / FH,
                    [(xlab + " (", False), ("C. elegans", True), (")", False)],
                    FS, FW)
    return yD - (H_TICK if ticks else 0)


def hsp90_style_panel(gene, disp_name, Lp, peps, tracks, domains, out,
                      FW=2.8, FS=5.0, sig=1.0, xstep=None, dom_lab_min=0.85,
                      dlab_fs=4.4, trk_bar_pt=4.8282, dom_bar_pt=4.2768,
                      sep=False,
                      leg=("> 2-fold protected", "> 2-fold exposed", "not significant"),
                      hdr="sites passing\n2-fold", guides=True, yticks=None,
                      ylim=None, unit_in=0.08):
    """Single-protein panel; writes <out>.png (600 dpi) and <out>.svg."""
    L, RGUT = 0.90, 0.44
    W = 0.80 * (FW - L - RGUT)
    H_XLAB, H_LEG, H_TOP = 0.13, 0.17, 0.15
    n = len(tracks)
    FH = H_TOP + block_h(n, peps, ylim, unit_in) + H_XLAB + H_LEG
    rc_arial(FS)
    fig = plt.figure(figsize=(FW, FH), dpi=300)
    panel_block(fig, Lp, peps, tracks, domains, L, FH - H_TOP, W, FW, FH,
                FS=FS, sig=sig, xstep=xstep, dom_lab_min=dom_lab_min,
                dlab_fs=dlab_fs, trk_bar_pt=trk_bar_pt, dom_bar_pt=dom_bar_pt,
                sep=sep, guides=guides, yticks=yticks, ylim=ylim,
                unit_in=unit_in, hdr=hdr, xlab=disp_name)
    hs = [mpl.patches.Patch(color=C_T1), mpl.patches.Patch(color=C_EX),
          mpl.patches.Patch(color=C_NS)]
    fig.legend(handles=hs, labels=list(leg), ncol=2, fontsize=FS, frameon=False,
               loc="lower left", bbox_to_anchor=(0.03, 0.02), handlelength=1.1,
               handleheight=0.7, columnspacing=1.0, handletextpad=0.4,
               borderaxespad=0.0, borderpad=0.0, labelspacing=0.35)
    fig.savefig(out + ".png", dpi=600, facecolor="white")
    fig.savefig(out + ".svg", format="svg", facecolor="white")
    return fig, FW, FH
