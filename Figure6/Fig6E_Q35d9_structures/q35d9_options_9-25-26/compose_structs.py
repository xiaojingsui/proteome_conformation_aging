"""Compose preview sheets of the structure-map options, with leader-line call-outs on the
segments that are changed in Q35 d9 but not in WT d9 (both vs WT d1)."""
import json
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from PIL import Image

RD = "struct_renders"
PURPLE_H, BLUE_H = "#800080", "#00aeef"


def load(c, v):
    return np.asarray(Image.open(f"{RD}/{c}_{v}.png").convert("RGB"))


def content_bbox(imgs, thr=245, pad=0.02):
    m = np.zeros(imgs[0].shape[:2], bool)
    for im in imgs:
        m |= (im < thr).any(axis=2)
    ys, xs = np.nonzero(m)
    H, W = m.shape
    p = int(pad * max(H, W))
    return max(0, xs.min() - p), min(W, xs.max() + p), max(0, ys.min() - p), min(H, ys.max() + p)


def pick_labels(exp_c, anchors, side="front", nmax=7, min_px=25):
    A = anchors[side]
    best = {}
    for s in exp_c["segs"]:
        a = A.get(str(s["id"]), {"n_px": 0})
        if a["n_px"] >= min_px and (s["key"] not in best or a["n_px"] > best[s["key"]][1]["n_px"]):
            best[s["key"]] = (s, a)
    items = sorted(best.values(), key=lambda t: -t[1]["n_px"])[:nmax]
    return items


def draw_panel(ax, img, bbox, title=None, items=(), margin=0.62, fs=5.0, title_col="0.15"):
    x0, x1, y0, y1 = bbox
    crop = img[y0:y1, x0:x1]
    h, w = crop.shape[:2]
    mw = margin * w if items else 0.02 * w
    ax.imshow(crop, extent=(0, w, h, 0), interpolation="lanczos")
    ax.set_xlim(-mw, w + mw); ax.set_ylim(h + 0.02 * h, -0.02 * h)
    ax.set_aspect("equal"); ax.axis("off")
    if title:
        ax.set_title(title, fontsize=fs + 0.6, fontweight="bold", color=title_col, pad=2)
    if not items:
        return
    # left / right columns by anchor x, spread vertically
    L, R = [], []
    for s, a in items:
        ax_, ay_ = a["x"] - x0, a["y"] - y0
        (L if ax_ < w / 2 else R).append((ay_, ax_, s))
    fig_ = ax.figure
    fig_.canvas.draw()
    bbx = ax.get_window_extent()
    data_per_in = (w + 2 * mw) / (bbx.width / fig_.dpi)
    nl = max(s["label"].count("\n") + 1 for s, _ in items)
    step = max(0.115 * h, nl * (fs - 0.6) * 1.25 / 72 * data_per_in)
    for col, xs_lab, ha in ((L, -0.06 * w, "right"), (R, w + 0.06 * w, "left")):
        col.sort()
        ys = [c[0] for c in col]
        # enforce spacing
        for i in range(1, len(ys)):
            ys[i] = max(ys[i], ys[i - 1] + step)
        if ys and len(ys) > 1:
            span = ys[-1] - ys[0]
            avail = 1.04 * h
            if span > avail:
                pass
        over = (ys[-1] - (h - 0.04 * h)) if ys else 0
        if over > 0:
            ys = [y - over for y in ys]
            for i in range(len(ys) - 2, -1, -1):
                ys[i] = min(ys[i], ys[i + 1] - step)
        for (ay, axx, s), yl in zip(col, ys):
            c = PURPLE_H if s["dir"] == "purple" else BLUE_H
            ax.plot([axx], [ay], "o", ms=1.6, mfc="black", mec="white", mew=0.3, zorder=6)
            ax.plot([axx, xs_lab + (0.02 * w if ha == "right" else -0.02 * w)], [ay, yl], color="0.15", lw=0.45, zorder=5)
            ax.text(xs_lab, yl, s["label"], fontsize=fs - 0.6, ha=ha, va="center", color="0.1", linespacing=1.05,
                    fontfamily="Arial Unicode MS")
