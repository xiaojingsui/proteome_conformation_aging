"""Hallmark-of-aging wheel (Fig 7A) as a clean SVG with ALL text at one editable font size.

Geometry (hub, 12 spokes, circle radii ~ protein counts, colours) is that of the Fig 7A panel scaled by a single
factor; text is plain <text>/<tspan> Arial at FONT_PT with text-anchor, so every string is one editable object.
"""
import math
import re
import xml.etree.ElementTree as ET
import pymupdf as fitz

FONT_PT = 16.0
S = FONT_PT / 7.0                      # source label size was 7 pt -> scale geometry so proportions are unchanged
FA = fitz.Font(fontfile="fonts/arial.ttf")
FB = fitz.Font(fontfile="fonts/arialbd.ttf")

# source-pt geometry of panel A (hub at 187.7, 165.7)
HUB = (187.7, 165.7, 26.37)
HALLMARKS = [  # name lines, count, cx, cy, r, side ('l'|'r'|'t'|'b'), flags
    (["Loss of proteostasis (PN)"], 440, 187.7, 65.8, 27.31, "t", "pn"),
    (["Altered intercellular", "communication"], 109, 237.7, 79.2, 17.84, "r", ""),
    (["Mitochondrial", "dysfunction"], 68, 274.2, 115.8, 15.87, "r", ""),
    (["Genomic instability"], 59, 287.6, 165.7, 15.36, "r", ""),
    (["Epigenetic", "alterations"], 49, 274.2, 215.6, 14.75, "r", ""),
    (["Innate immunity / defense", "(inflammation analog)"], 43, 237.7, 252.1, 14.35, "r", ""),
    (["Dysbiosis"], 31, 187.7, 265.5, 13.47, "b", ""),
    (["Disabled", "macroautophagy"], 16, 137.8, 252.1, 12.06, "l", ""),
    (["Deregulated", "nutrient sensing"], 11, 101.3, 215.6, 11.45, "l", ""),
    (["Stem cell exhaustion"], 2, 87.9, 165.7, 9.74, "l", "dashed"),
    (["Cellular senescence"], 2, 101.3, 115.8, 9.74, "l", "dashed"),
    (["Telomere attrition"], 1, 137.8, 79.2, 9.37, "l", "dashed"),
]
C = dict(pn_fill="#c0392b", pn_stroke="#7d1f16", grey_fill="#cbcdd3", grey_stroke="#9a9ea3",
         dash_fill="#f6f7f8", dash_stroke="#808285", hub_fill="#f5efe6", hub_stroke="#8a7a63",
         spoke="#c2c5ca", label="#43464b", count="#33363a", title="#000000", pn_title="#7d1f16",
         hub_text="#5a4a33", hub_sub="#7a6a53", foot="#555555")


def _w(text, bold=False, size=FONT_PT):
    return (FB if bold else FA).text_length(text, size)


def build(out_path, font_pt=FONT_PT, geom_scale=None):
    """geom_scale: scale of the wheel geometry relative to the Fig 7A source (default font_pt/7, i.e. text and
    geometry scaled together)."""
    global FONT_PT, S
    FONT_PT = font_pt
    S = font_pt / 7.0 if geom_scale is None else geom_scale
    lh = 1.15 * font_pt                              # line pitch for multi-line labels
    gap = 0.55 * font_pt                             # circle edge -> label gap
    pad = 1.2 * font_pt

    # --- pre-compute label boxes to size the canvas
    items = []
    for lines, n, cx, cy, r, side, flag in HALLMARKS:
        X, Y, R = cx * S, cy * S, r * S
        wmax = max(_w(t) for t in lines)
        h = lh * len(lines)
        if side == "r":
            anchor, tx, ty0 = "start", X + R + gap, Y - h / 2 + 0.8 * font_pt
            box = (tx, ty0 - 0.8 * font_pt, tx + wmax, ty0 - 0.8 * font_pt + h)
        elif side == "l":
            anchor, tx, ty0 = "end", X - R - gap, Y - h / 2 + 0.8 * font_pt
            box = (tx - wmax, ty0 - 0.8 * font_pt, tx, ty0 - 0.8 * font_pt + h)
        elif side == "b":
            anchor, tx, ty0 = "middle", X, Y + R + gap + 0.8 * font_pt
            box = (X - wmax / 2, Y + R + gap, X + wmax / 2, Y + R + gap + h)
        else:  # top: PN title sits above the big circle
            anchor, tx, ty0 = "middle", X, Y - R - gap - (len(lines) - 1) * lh - 0.25 * font_pt
            box = (X - wmax / 2, ty0 - 0.8 * font_pt, X + wmax / 2, Y - R - gap)
        items.append(dict(lines=lines, n=n, X=X, Y=Y, R=R, side=side, flag=flag, anchor=anchor, tx=tx, ty0=ty0, box=box))

    HX, HY, HR = HUB[0] * S, HUB[1] * S, HUB[2] * S
    hub_lines = 3 if HR >= 1.55 * lh + 0.3 * font_pt else 1     # small hub: keep "Aging" only, sub-lines move to title
    HR = max(HR, _w("Aging", True) / 2 + 0.45 * font_pt)

    for it in items:                                  # re-derive label anchors from the (possibly enlarged) radii
        X, Y, R = it["X"], it["Y"], max(it["R"], (_w(str(it["n"]), True) / 2 + 0.28 * font_pt), 0.62 * font_pt)
        it["R"] = R
        wmax = max(_w(t) for t in it["lines"]); h = lh * len(it["lines"])
        if it["side"] == "r":
            it["tx"], it["ty0"] = X + R + gap, Y - h / 2 + 0.8 * font_pt
            it["box"] = (it["tx"], it["ty0"] - 0.8 * font_pt, it["tx"] + wmax, it["ty0"] - 0.8 * font_pt + h)
        elif it["side"] == "l":
            it["tx"], it["ty0"] = X - R - gap, Y - h / 2 + 0.8 * font_pt
            it["box"] = (it["tx"] - wmax, it["ty0"] - 0.8 * font_pt, it["tx"], it["ty0"] - 0.8 * font_pt + h)
        elif it["side"] == "b":
            it["tx"], it["ty0"] = X, Y + R + gap + 0.8 * font_pt
            it["box"] = (X - wmax / 2, Y + R + gap, X + wmax / 2, Y + R + gap + h)
        else:
            it["tx"], it["ty0"] = X, Y - R - gap - (len(it["lines"]) - 1) * lh - 0.25 * font_pt
            it["box"] = (X - wmax / 2, it["ty0"] - 0.8 * font_pt, X + wmax / 2, Y - R - gap)
    title = ["Loss of proteostasis is the predominant hallmark of aging",
             "in the conformationally-altered proteome" if hub_lines == 3 else "in the conformationally-altered C. elegans proteome"]
    foot1 = "Circle size scales with number of conformationally altered proteins; red = significantly enriched (BH adj-p < 0.05)"
    foot2 = ("Limited or absent in post-mitotic adult ", "C. elegans", " soma")

    x0 = min(b["box"][0] for b in items) - pad
    x1 = max(b["box"][2] for b in items) + pad
    title_h = 2 * lh
    pn_top = min(b["box"][1] for b in items)
    y_title0 = pn_top - 0.9 * lh - title_h            # baseline of title line 1 sits above PN label
    y0 = y_title0 - 0.8 * font_pt - pad
    y_body_end = max(b["box"][3] for b in items)
    y_foot1 = y_body_end + 1.6 * lh
    y_foot2 = y_foot1 + lh
    y1 = y_foot2 + 0.35 * font_pt + pad
    W, H = x1 - x0, y1 - y0
    tw_ = max(_w(t) for t in title + [foot1])
    if tw_ + 2 * pad > W:                               # widen symmetrically if the title/footnote is the widest thing
        extra = (tw_ + 2 * pad - W) / 2
        x0 -= extra; x1 += extra; W = x1 - x0
    cxm = (x0 + x1) / 2

    ET.register_namespace("", "http://www.w3.org/2000/svg")
    svg = ET.Element("svg", xmlns="http://www.w3.org/2000/svg", width=f"{W:.1f}", height=f"{H:.1f}",
                     viewBox=f"{x0:.2f} {y0:.2f} {W:.2f} {H:.2f}")
    style = ET.SubElement(svg, "style")
    style.text = (f"text{{font-family:Arial,Helvetica,sans-serif;font-size:{font_pt:g}px}}"   # 1 user unit = 1 pt (Illustrator import)
                  ".b{font-weight:bold}.i{font-style:italic}")
    ET.SubElement(svg, "rect", x=f"{x0:.2f}", y=f"{y0:.2f}", width=f"{W:.2f}", height=f"{H:.2f}", fill="#ffffff")

    def text(parent, x, y, s, fill, anchor="start", cls=None, **kw):
        a = dict(x=f"{x:.2f}", y=f"{y:.2f}", fill=fill)
        if anchor != "start":
            a["text-anchor"] = anchor
        if cls:
            a["class"] = cls
        a.update(kw)
        el = ET.SubElement(parent, "text", **a)
        el.text = s
        return el

    g_sp = ET.SubElement(svg, "g", id="spokes", fill="none")
    g_ci = ET.SubElement(svg, "g", id="circles")
    g_tx = ET.SubElement(svg, "g", id="labels")

    # spokes: hub edge -> circle edge
    for it in items:
        dx, dy = it["X"] - HX, it["Y"] - HY
        L = math.hypot(dx, dy); ux, uy = dx / L, dy / L
        pn = it["flag"] == "pn"
        ET.SubElement(g_sp, "line", x1=f"{HX + ux * HR:.2f}", y1=f"{HY + uy * HR:.2f}",
                      x2=f"{it['X'] - ux * it['R']:.2f}", y2=f"{it['Y'] - uy * it['R']:.2f}",
                      stroke=C["pn_fill"] if pn else C["spoke"], **{"stroke-width": f"{(1.8 if pn else 0.8) * S:.2f}"})

    # hub
    ET.SubElement(g_ci, "circle", cx=f"{HX:.2f}", cy=f"{HY:.2f}", r=f"{HR:.2f}", fill=C["hub_fill"],
                  stroke=C["hub_stroke"], **{"stroke-width": f"{0.9 * S:.2f}"})
    if hub_lines == 3:
        text(g_tx, HX, HY - 0.75 * font_pt, "Aging", C["hub_text"], "middle", "b i")
        text(g_tx, HX, HY + 0.40 * font_pt, "C. elegans", C["hub_sub"], "middle", "i")
        text(g_tx, HX, HY + 1.50 * font_pt, "proteome", C["hub_sub"], "middle", "i")
    else:
        text(g_tx, HX, HY + 0.36 * font_pt, "Aging", C["hub_text"], "middle", "b i")

    # hallmark circles, counts, labels
    for it in items:
        pn, dashed = it["flag"] == "pn", it["flag"] == "dashed"
        a = dict(cx=f"{it['X']:.2f}", cy=f"{it['Y']:.2f}", r=f"{it['R']:.2f}")
        if pn:
            a.update(fill=C["pn_fill"], stroke=C["pn_stroke"], **{"stroke-width": f"{1.0 * S:.2f}"})
        elif dashed:
            a.update(fill=C["dash_fill"], stroke=C["dash_stroke"], **{"stroke-width": f"{0.6 * S:.2f}",
                                                                      "stroke-dasharray": f"{1.8 * S:.2f} {1.2 * S:.2f}"})
        else:
            a.update(fill=C["grey_fill"], stroke=C["grey_stroke"], **{"stroke-width": f"{0.6 * S:.2f}"})
        ET.SubElement(g_ci, "circle", **a)
        text(g_tx, it["X"], it["Y"] + 0.36 * font_pt, str(it["n"]), "#ffffff" if pn else C["count"], "middle", "b")
        for k, ln in enumerate(it["lines"]):
            text(g_tx, it["tx"], it["ty0"] + k * lh, ln, C["pn_title"] if pn else C["label"], it["anchor"], "b" if pn else None)

    # title and footnotes
    g_t = ET.SubElement(svg, "g", id="title")
    for k, ln in enumerate(title):
        el = text(g_t, cxm, y_title0 + k * lh, None, C["title"], "middle")
        el.text = ""
        el.set("{http://www.w3.org/XML/1998/namespace}space", "preserve")
        for part in re.split(r"(C\. elegans)", ln):          # italicise the species name where it occurs
            if not part:
                continue
            sp = ET.SubElement(el, "tspan"); sp.text = part
            if part == "C. elegans":
                sp.set("class", "i")
    g_f = ET.SubElement(svg, "g", id="footnote")
    text(g_f, cxm, y_foot1, foot1, C["foot"], "middle")
    kr = 0.42 * font_pt
    wsum = sum(_w(t) for t in foot2)
    xk = cxm - (2 * kr + 0.5 * font_pt + wsum) / 2
    ET.SubElement(g_f, "circle", cx=f"{xk + kr:.2f}", cy=f"{y_foot2 - 0.34 * font_pt:.2f}", r=f"{kr:.2f}",
                  fill=C["dash_fill"], stroke=C["dash_stroke"], **{"stroke-width": "1", "stroke-dasharray": "2.2 1.5"})
    tf = text(g_f, xk + 2 * kr + 0.5 * font_pt, y_foot2, None, C["foot"])
    tf.text = ""
    tf.set("{http://www.w3.org/XML/1998/namespace}space", "preserve")
    for t, cls in zip(foot2, (None, "i", None)):
        sp = ET.SubElement(tf, "tspan"); sp.text = t
        if cls:
            sp.set("class", cls)

    ET.ElementTree(svg).write(out_path, encoding="utf-8", xml_declaration=True)
    return dict(width_pt=round(W, 1), height_pt=round(H, 1), width_cm=round(W / 72 * 2.54, 1), height_cm=round(H / 72 * 2.54, 1),
                items=[(it["lines"][0], it["box"]) for it in items])
