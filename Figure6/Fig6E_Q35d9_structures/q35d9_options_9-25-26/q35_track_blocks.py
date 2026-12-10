"""Multi-comparison LiP site-track blocks (format of Figure2/helpers/lip_site_track_panel.py).

Extends panel_block/grid_block to show several comparisons for one protein:
  strips   one or more accessibility strips on a common log2 scale (0.08 in / unit)
           each strip: dict(label, color, peps, ghost=None)
             peps  -> filled bars   (value = protection; coloured if |v| >= sig, else light grey)
             ghost -> outline bars  (value = protection of the reference comparison;
                                     solid outline if significant in the reference, dotted if not)
  tracks   [(label, residues)]
  mode     "single"  ticks coloured by class_sets[0]
           "multi"   one sub-row per class set (k = len(class_sets)), counts per sub-row
           "novelty" ticks coloured by class_sets[1] (Q35); residues also hit in class_sets[0]
                     (WT) are 'shared', residues hit only in Q35 are 'new' (black over-line),
                     residues hit only in WT are drawn pale ('lost'); counts 'WT -> Q35 / n'
Requires the lip_site_track_panel module globals: C_T1, C_EX, C_NS, H_TRK, H_DOM, G2, H_TICK, G_TIER,
residue_class, italic_row.
"""
import math
import numpy as np
import matplotlib as mpl

PALE = {"t1": "#d7c1e3", "ex": "#b5e5f8"}
Q35_GREEN = "#238b45"
WT_GREY = "0.20"


def _cls(w, peps, sig):
    return residue_class(w, peps, sig) if peps is not None and len(peps) else "ns"


def yaxis_multi(strips, pad=0.12, force=None):
    if force is not None:
        return force
    vals = []
    for s in strips:
        for k in ("peps", "ghost"):
            p = s.get(k)
            if p is not None and len(p):
                vals += list(p.value.values)
    vmax = max([0.0] + vals); vmin = min([0.0] + vals)
    hi = max(vmax + pad if vmax > 0 else pad, 1.0 + pad)   # every strip shows at least 0..1
    lo = vmin - pad if vmin < 0 else 0.0
    ticks = list(range(math.ceil(lo), math.floor(hi) + 1))
    return (lo, hi), sorted(ticks, reverse=True)


def mblock_h(strips, n_tracks, mode, k_sets=1, unit_in=0.08, g_strip=0.045, g1=0.06,
             n_dom=1, sub_h=0.068, sub_gap=0.030, ylim=None):
    lo, hi = ylim if ylim else yaxis_multi(strips)[0]
    hs = len(strips) * unit_in * (hi - lo) + (len(strips) - 1) * g_strip
    if mode == "multi":
        ht = n_tracks * (k_sets * sub_h + sub_gap)
    else:
        ht = n_tracks * H_TRK
    return (hs + (g1 + ht if n_tracks else 0) + (G2 if n_tracks else G2 + 0.05)
            + n_dom * H_DOM + (n_dom - 1) * G_TIER + H_TICK)


def mblock(fig, Lp, strips, tracks, domains, x0, ytop, W, FW, FH, *, mode="single",
           class_sets=(), set_labels=(), set_colors=(), FS=5.0, sig=1.0, unit_in=0.08,
           g_strip=0.045, g1=0.06, gene=None, gx=None, gene_fs=6.0, hdr=None,
           ylab="Log\u2082\n(vs WT d1)", ylab_fs=None, ylab_dx=0.195, ylim=None, yticks=None,
           strip_lab=True, sub_h=0.068, sub_gap=0.030, trk_bar_pt=4.8282, sub_bar_pt=3.6,
           dom_bar_pt=4.2768, dlab_fs=4.4, dlab_min_fs=2.4, nd="n.d.", counts_out=None, xlab=None):
    """Draw one protein block; returns bottom y (inches)."""
    rows = domains if domains and isinstance(domains[0], list) else [domains]
    if ylim is None or yticks is None:
        (lo, hi), tk = yaxis_multi(strips)
        ylim = ylim or (lo, hi); yticks = yticks or tk
    lo, hi = ylim
    hS = unit_in * (hi - lo)
    ax_ = lambda yin, hin: fig.add_axes([x0 / FW, yin / FH, W / FW, hin / FH])
    if ylab_fs is None: ylab_fs = FS - 0.4
    if gx is None: gx = x0 - 0.64

    # ---------------- strips ----------------
    y = ytop
    strip_axes = []
    for s in strips:
        yS = y - hS
        axP = ax_(yS, hS)
        axP.axhline(0, color="0.35", lw=0.4, clip_on=False, zorder=2)
        peps = s.get("peps")
        if peps is not None:
            for r in peps.itertuples():
                col = C_T1 if r.value >= sig else (C_EX if r.value <= -sig else "#dcdcdc")
                if not getattr(r, "sig", True):
                    col = "#dcdcdc"
                axP.fill_between([r.start - 0.5, r.end + 0.5], 0, [r.value] * 2,
                                 color=col, lw=0, zorder=3)
        ghost = s.get("ghost")
        if ghost is not None:
            for r in ghost.itertuples():
                solid = bool(getattr(r, "sig", True))
                axP.add_patch(mpl.patches.Rectangle(
                    (r.start - 0.5, 0), (r.end - r.start + 1), r.value, fill=False,
                    edgecolor="0.10" if solid else "0.45", lw=0.45 if solid else 0.4,
                    ls="-" if solid else (0, (1.2, 0.9)), zorder=4, joinstyle="miter"))
        axP.set_xlim(1, Lp); axP.set_ylim(lo, hi)
        axP.set_xticks([]); axP.set_yticks(yticks)
        axP.tick_params(axis="y", pad=1, labelsize=FS)
        for sp in ("top", "right", "bottom"): axP.spines[sp].set_visible(False)
        if strip_lab and s.get("label"):
            fig.text((x0 + W + 0.035) / FW, (yS + hS) / FH, s["label"], fontsize=FS - 0.4,
                     color=s.get("color", "0.2"), va="top", ha="left",
                     fontweight="bold", linespacing=1.0)
        strip_axes.append(axP)
        y = yS - g_strip
    y_strip_bottom = y + g_strip

    # y label spanning the strip group
    ytop_s, ybot_s = ytop, y_strip_bottom
    tl = fig.text((x0 - ylab_dx) / FW, ((ytop_s + ybot_s) / 2) / FH, ylab, fontsize=ylab_fs,
                  rotation=90, va="center", ha="center", linespacing=1.05,
                  fontfamily="Arial Unicode MS")
    if gene:
        fig.text(gx / FW, ytop / FH, gene, fontsize=gene_fs, fontweight="bold", va="top", ha="left")

    # ---------------- tracks ----------------
    n = len(tracks)
    MW = max(2.0, Lp / 165)
    k = len(class_sets)
    rec = []
    if n:
        if mode == "multi":
            pitch = k * sub_h + sub_gap
            hT = n * pitch
        else:
            hT = n * H_TRK
        yI = y_strip_bottom - g1 - hT
        axI = ax_(yI, hT)
        axI.set_xlim(1, Lp); axI.set_ylim(0, hT)
        for sp in ("top", "right", "left", "bottom"): axI.spines[sp].set_visible(False)
        axI.set_xticks([]); axI.set_yticks([])
        ylabs = []
        for i, (lab, res) in enumerate(tracks):
            if mode == "multi":
                ytr_top = hT - i * pitch - sub_gap / 2
                centres = [ytr_top - (j + 0.5) * sub_h for j in range(k)]
                bh = sub_bar_pt / 72
                hits = []
                for j in range(k):
                    cls = {w: _cls(w, class_sets[j], sig) for w in res}
                    for c_, col, z in (("ns", C_NS, 3), ("ex", C_EX, 4), ("t1", C_T1, 5)):
                        sel = [w for w in res if cls[w] == c_]
                        if sel:
                            axI.bar(sel, bh, bottom=centres[j] - bh / 2, width=MW, color=col,
                                    lw=0, zorder=z)
                    h = sum(1 for w in res if cls[w] != "ns"); hits.append(h)
                    if res:
                        fig.text((x0 + W + 0.035) / FW, (yI + centres[j]) / FH, f"{h}/{len(res)}",
                                 fontsize=FS - 0.5, va="center", ha="left",
                                 color=C_T1 if h else "0.5")
                if not res:
                    fig.text((x0 + W + 0.035) / FW, (yI + (centres[0] + centres[-1]) / 2) / FH, nd,
                             fontsize=FS - 0.5, va="center", ha="left", color="0.5")
                ylabs.append((lab, yI + (centres[0] + centres[-1]) / 2))
                rec.append(dict(track=lab, n=len(res), **{f"hits_{set_labels[j] if set_labels else j}": hits[j] for j in range(k)}))
            else:
                yc = hT - (i + 0.5) * H_TRK
                bh = trk_bar_pt / 72
                if mode == "novelty":
                    wt = {w: _cls(w, class_sets[0], sig) for w in res}
                    q = {w: _cls(w, class_sets[1], sig) for w in res}
                    new_runs = []
                    for w in res:
                        if q[w] != "ns":
                            col = C_T1 if q[w] == "t1" else C_EX; z = 5
                        elif wt[w] != "ns":
                            col = PALE[wt[w]]; z = 4
                        else:
                            col = C_NS; z = 3
                        axI.bar([w], bh, bottom=yc - bh / 2, width=MW, color=col, lw=0, zorder=z)
                    newres = sorted(w for w in res if q[w] != "ns" and wt[w] == "ns")
                    # group contiguous new residues (gap <= 3) into over-lines
                    runs = []
                    for w in newres:
                        if runs and w - runs[-1][1] <= 3: runs[-1][1] = w
                        else: runs.append([w, w])
                    for a, b in runs:
                        axI.plot([a - MW / 2, b + MW / 2], [yc + bh / 2 + 0.012] * 2, color="0.05",
                                 lw=0.7, solid_capstyle="butt", zorder=6, clip_on=False)
                    hw = sum(1 for w in res if wt[w] != "ns"); hq = sum(1 for w in res if q[w] != "ns")
                    txt = f"{hw}\u2192{hq}/{len(res)}" if res else nd
                    fig.text((x0 + W + 0.035) / FW, (yI + yc) / FH, txt, fontsize=FS - 0.3,
                             va="center", ha="left",
                             color=(C_T1 if hq > hw else ("0.25" if hq or hw else "0.5")) if res else "0.5",
                             fontweight=("bold" if res and hq > hw else "normal"))
                    rec.append(dict(track=lab, n=len(res), hits_WT=hw, hits_Q35=hq, new_in_Q35=len(newres),
                                    lost_in_Q35=sum(1 for w in res if wt[w] != "ns" and q[w] == "ns")))
                else:
                    cls = {w: _cls(w, class_sets[0], sig) for w in res}
                    for c_, col, z in (("ns", C_NS, 3), ("ex", C_EX, 4), ("t1", C_T1, 5)):
                        sel = [w for w in res if cls[w] == c_]
                        if sel:
                            axI.bar(sel, bh, bottom=yc - bh / 2, width=MW, color=col, lw=0, zorder=z)
                    h = sum(1 for w in res if cls[w] != "ns")
                    fig.text((x0 + W + 0.035) / FW, (yI + yc) / FH, f"{h}/{len(res)}" if res else nd,
                             fontsize=FS, va="center", ha="left",
                             color=(C_T1 if h else "0.5") if res else "0.5")
                    rec.append(dict(track=lab, n=len(res), hits=h))
                ylabs.append((lab, yI + yc))
        for lab, yy in ylabs:
            fig.text((x0 - 0.03) / FW, yy / FH, lab, fontsize=FS, va="center", ha="right")
        if hdr:
            fig.text((x0 + W + 0.035) / FW, (yI + hT + 0.012) / FH, hdr, fontsize=FS - 0.6,
                     color="0.45", va="bottom", ha="left", linespacing=1.25)
    else:
        yI = y_strip_bottom
    if counts_out is not None:
        counts_out.extend(rec)

    # ---------------- domain bar(s) + residue axis ----------------
    nd_rows = len(rows)
    yD = yI - (G2 if n else G2 + 0.05) - nd_rows * H_DOM - (nd_rows - 1) * G_TIER
    dbh = (dom_bar_pt / 72) / H_DOM
    axDs = []
    for j, row in enumerate(rows):
        yj = yD + (nd_rows - 1 - j) * (H_DOM + G_TIER)
        axj = ax_(yj, H_DOM)
        axj.add_patch(mpl.patches.Rectangle((1, 0.5 - dbh / 2), Lp - 1, dbh, facecolor="#e6e6e6",
                                            lw=0, zorder=1))
        axj.set_xlim(1, Lp); axj.set_ylim(0, 1); axj.set_yticks([]); axj.set_xticks([])
        for sp in ("top", "right", "left", "bottom"): axj.spines[sp].set_visible(False)
        axDs.append(axj)
    rend = fig.canvas.get_renderer()
    for j, row in enumerate(rows):
        axj = axDs[j]
        for lab, a, b, fc in row:
            axj.add_patch(mpl.patches.Rectangle((a, 0.5 - dbh / 2), b - a, dbh, facecolor=fc,
                                                edgecolor="none", zorder=3))
            if lab:
                box = (b - a) / Lp * W
                tx = axj.text((a + b) / 2, 0.5, lab, ha="center", va="center", color="white", zorder=4)
                f = dlab_fs
                while True:
                    tx.set_fontsize(f)
                    if tx.get_window_extent(rend).width / fig.dpi <= 0.85 * box: break
                    f = round(f - 0.2, 1)
                    if f < dlab_min_fs:
                        tx.set_fontsize(dlab_min_fs); break
    axD = axDs[-1]
    step = 100 if Lp <= 700 else 200
    tk = [1] + list(range(step, Lp, step)) + [Lp]
    if len(tk) > 2 and (tk[-1] - tk[-2]) < 0.11 * Lp: tk = tk[:-2] + [tk[-1]]
    axD.set_xticks(tk); axD.tick_params(axis="x", labelsize=FS, pad=1)
    axD.spines["bottom"].set_visible(True)
    if xlab:
        italic_row(fig, (x0 + W / 2) / FW, (yD - H_TICK) / FH,
                   [(xlab + " (", False), ("C. elegans", True), (")", False)], FS, FW)
        return yD - H_TICK - 0.10
    return yD - H_TICK
