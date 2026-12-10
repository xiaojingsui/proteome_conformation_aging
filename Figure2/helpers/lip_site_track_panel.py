"""Site-track panel in the DAF-21/HSP90 panel format.

Visual grammar: PK-accessibility strip, one row per annotated site set with
hit/total at the right, a segmented domain bar carrying the residue axis,
italic-species axis title, legend at the foot.  Sizes are in inches.

`panel_block` draws one protein into an existing figure at a given origin, so
the same grammar builds a single panel or a multi-protein grid.
`hsp90_style_panel` is the single-protein wrapper (figure sized to the block).
`grid_block` is the per-block wrapper for multi-protein grids in the current
house style (CCT / proteasome Panel D, Sept 2026): tick numbers on every strip,
a two-line "Log2 / (d9/d1)" label per strip, subunit name in the left gutter,
"sites passing 2-fold" directly above the first count, data-driven y range,
every domain label inside its box.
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


def block_h(n_tracks, peps, ylim=None, unit_in=0.08, ticks=True, n_dom=1, g1=None):
    """height in inches of one protein block (strip -> residue tick labels)"""
    if g1 is None: g1 = G1
    return (strip_h(peps, ylim, unit_in)
            + (g1 + n_tracks * H_TRK if n_tracks else 0)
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
                xlab=None, ticks=True, nd="n.d.", dlab_min_fs=2.4, dlab_drop=False,
                g1=None):
    """Draw one protein at (x0, ytop) in inches; returns the bottom y in inches.

    Lp        chain length; peps DataFrame[start, end, value] (plotted protection)
    tracks    [(label, [residues])] top to bottom; an empty residue list draws
              the row label with `nd` in the right gutter
    domains   [(label, start, end, facecolor)]; '' label = unlabelled segment.
              A list of such lists stacks one domain bar per row, for proteins
              whose annotated domains overlap (e.g. TPR and PCI in RPN-3).
    g1        gap between the strip and the first track row (in); default G1
              = 0.01 (single panels). Grids use 0.06 so the "0" tick label
              clears the first track label when the strip has no negative axis.
    dlab_min_fs / dlab_drop
              domain labels start at dlab_fs and step down 0.2 pt until they
              fit inside their box; below dlab_min_fs the label is kept at
              dlab_min_fs (default) or removed (dlab_drop=True).
    Returns the bottom y in inches; the axes just added are fig.axes[n0:]
    (strip first, then the track axis, then the domain bar(s) top to bottom).
    """
    rows = domains if domains and isinstance(domains[0], list) else [domains]
    if g1 is None: g1 = G1
    lo, hi = ylim or sym_lim(peps)
    H_STRIP = unit_in * (hi - lo)
    n = len(tracks)
    ax_ = lambda yin, hin: fig.add_axes([x0 / FW, yin / FH, W / FW, hin / FH])

    yS = ytop - H_STRIP
    yI = yS - g1 - n * H_TRK if n else yS
    nd_rows = len(rows)
    yD = (yI - (G2 if n else G2 + 0.05)
          - nd_rows * H_DOM - (nd_rows - 1) * G_TIER)

    # ---- PK-accessibility strip -----------------------------------------
    axP = ax_(yS, H_STRIP)
    # clip_on=False: when the axis starts at 0 the zero line sits on the axes
    # edge and would otherwise be half-clipped (thinner than in strips whose
    # range spans zero)
    axP.axhline(0, color="0.35", lw=0.4, clip_on=False, zorder=2)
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
            rend_ = fig.canvas.get_renderer()
            fs_try = dlab_fs
            while True:
                tx.set_fontsize(fs_try)
                if tx.get_window_extent(rend_).width / fig.dpi <= dom_lab_min * box:
                    break
                fs_try = round(fs_try - 0.2, 1)
                if fs_try < dlab_min_fs:
                    if dlab_drop:
                        tx.remove()
                    else:
                        tx.set_fontsize(dlab_min_fs)
                    break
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


def yaxis_auto(peps, pad=0.12):
    """(ylim, yticks) from a protein's own peptide range: the axis runs from 0
    to the data extreme on each side that has data - no negative axis when
    nothing is exposed - with integer ticks only (largest first)."""
    import math
    vmax = max(0.0, float(peps.value.max())) if len(peps) else 0.0
    vmin = min(0.0, float(peps.value.min())) if len(peps) else 0.0
    hi = vmax + pad if vmax > 0 else pad
    lo = vmin - pad if vmin < 0 else 0.0
    ticks = list(range(math.ceil(lo), math.floor(hi) + 1))
    return (lo, hi), sorted(ticks, reverse=True)


def grid_block(fig, Lp, peps, tracks, domains, x0, ytop, W, FW, FH, gene,
               gx=None, FS=5.0, sig=1.0, hdr=None, gene_fs=6.0, ylab_fs=None,
               ylab_dx=0.195, unit_in=0.08, ylim=None, yticks=None, g1=0.06, **kw):
    """One protein block in the multi-protein grid style (CCT / Panel D).

    Same arguments as panel_block plus:
      gene     subunit name, bold `gene_fs` pt, left gutter at x=`gx` (inches,
               default x0 - 0.64), top-aligned with the strip
      hdr      e.g. "sites passing\n2-fold" - drawn directly above the first
               count (bottom-aligned to the top of the track axis). Pass it for
               the first block of a column only.
      ylim / yticks default to yaxis_auto(peps): data-driven range.
      g1       strip-to-track gap, 0.06 in (pass the same value to block_h).
    Every strip gets tick numbers and a two-line "Log2 / (d9/d1)" label
    (ylab_fs, default FS-0.4) anchored at the strip base, centred on the strip
    when the strip is taller than the label.  Returns the bottom y in inches.
    """
    if ylim is None or yticks is None:
        al, at = yaxis_auto(peps)
        ylim = ylim if ylim is not None else al
        yticks = yticks if yticks is not None else at
    if gx is None: gx = x0 - 0.64
    if ylab_fs is None: ylab_fs = FS - 0.4
    n0 = len(fig.axes)
    yb = panel_block(fig, Lp, peps, tracks, domains, x0, ytop, W, FW, FH, FS=FS,
                     sig=sig, ylim=ylim, yticks=yticks, unit_in=unit_in,
                     ylabel=False, ytk=True, hdr=None, gene=None, g1=g1, **kw)
    new_ax = sorted(fig.axes[n0:], key=lambda a: a.get_position().y1, reverse=True)
    bb = new_ax[0].get_position()
    tl = fig.text((x0 - ylab_dx) / FW, bb.y0 - 0.01 / FH, "Log\u2082\n(d9/d1)",
                  fontsize=ylab_fs, rotation=90, va="bottom", ha="center",
                  linespacing=1.05, fontfamily="Arial Unicode MS")
    lab_h = tl.get_window_extent(fig.canvas.get_renderer()).height / fig.dpi
    if (bb.y1 - bb.y0) * FH > lab_h:
        tl.set_va("center"); tl.set_y((bb.y0 + bb.y1) / 2)
    fig.text(gx / FW, bb.y1, gene, fontsize=gene_fs, fontweight="bold",
             va="top", ha="left")
    if hdr and len(tracks):
        axT = new_ax[1]
        fig.text((x0 + W + 0.035) / FW, axT.get_position().y1 + 0.012 / FH, hdr,
                 fontsize=FS - 0.6, color="0.45", va="bottom", ha="left",
                 linespacing=1.25)
    return yb


def text_collisions(fig, keys=("Log\u2082\n(d9/d1)",)):
    """Bounding-box audit: list of (y_in, key_text, other_text) for every
    figure text whose string is in `keys` (or is bold italic - module headers) that
    overlaps another label, tick label included.  Empty list = clean."""
    fig.canvas.draw()
    alltxt = ([t for t in fig.texts if t.get_text()]
              + [tl for ax in fig.axes for tl in ax.get_xticklabels() + ax.get_yticklabels()
                 if tl.get_text()])
    # italic+bold = module headers; plain italic = the species piece of the axis title
    ks = [t for t in fig.texts if t.get_text() in keys
          or (t.get_style() == "italic" and t.get_weight() in ("bold", 700))]
    return [(round(k.get_window_extent().y0 / fig.dpi, 2), k.get_text()[:12], o.get_text()[:20])
            for k in ks for o in alltxt
            if o is not k and k.get_window_extent().overlaps(o.get_window_extent())]
