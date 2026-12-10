"""Fig 7A hallmark wheel, poster version (edits a copy of the figure page; the source file is never modified).

- Telomere attrition, cellular senescence, stem cell exhaustion: circle redrawn with a dashed grey outline and a
  lighter fill (hallmarks limited or absent in post-mitotic adult C. elegans soma); counts re-set on top.
- "Chronic inflammation" relabelled "Innate immunity / defense" + "(inflammation analog)" (two lines, same font).
- New footnote line under the existing one: dashed-circle key + "Limited or absent in post-mitotic adult
  C. elegans soma".
"""
import math
import pymupdf as fitz

DASHED_LABELS = ["Telomere attrition", "Cellular senescence", "Stem cell exhaustion"]
FILL = (0.965, 0.968, 0.972)
STROKE = (0.50, 0.51, 0.53)
DASH = "[1.8 1.2] 0"
FONT_R = fitz.Font(fontfile="fonts/arial.ttf")
FONT_B = fitz.Font(fontfile="fonts/arialbd.ttf")
FONT_I = fitz.Font(fontfile="fonts/ariali.ttf")


def _rgb(c):
    return ((c >> 16) & 255) / 255, ((c >> 8) & 255) / 255, (c & 255) / 255


def _spans(pg, x_max):
    return [s for b in pg.get_text("dict")["blocks"] for l in b.get("lines", []) for s in l["spans"]
            if s["bbox"][0] < x_max and s["text"].strip()]


def _center(bb):
    return fitz.Point((bb[0] + bb[2]) / 2, (bb[1] + bb[3]) / 2)


def edit_wheel(src_path, out_path, x_max=405.0):
    doc = fitz.open(src_path)
    pg = doc[0]
    spans = _spans(pg, x_max)
    one = lambda t: [s for s in spans if s["text"].strip() == t]
    dr = pg.get_drawings()

    # --- the three circles and their counts
    counts = [s for s in spans if s["text"].strip() in ("1", "2")]
    circles = []
    for lab in DASHED_LABELS:
        L = one(lab)
        assert len(L) == 1, (lab, len(L))
        lc = _center(L[0]["bbox"])
        s = min(counts, key=lambda c: lc.distance_to(_center(c["bbox"])))
        c = _center(s["bbox"])
        circ = [d for d in dr if d["rect"].contains(c) and d["rect"].width < 50
                and abs(d["rect"].width - d["rect"].height) < 1.0]
        assert len(circ) == 1, (lab, len(circ))
        circles.append({"label": lab, "count": s, "rect": fitz.Rect(circ[0]["rect"]),
                        "stroke_w": circ[0].get("width") or 0.6})
    assert sorted(c["count"]["text"].strip() for c in circles) == ["1", "2", "2"]

    # --- label to relabel, two-line pitch, footnote
    chronic = one("Chronic inflammation")
    assert len(chronic) == 1
    chronic = chronic[0]
    pitch = one("communication")[0]["origin"][1] - one("Altered intercellular")[0]["origin"][1]
    foot = [s for s in spans if s["text"].startswith("Circle size scales")][0]

    # --- remove old circles (paths fully inside), their count text, and the old label text
    for c in circles:
        R = c["rect"]
        pg.add_redact_annot(fitz.Rect(R.x0 - 0.8, R.y0 - 0.8, R.x1 + 0.8, R.y1 + 0.8), fill=False)
    b = chronic["bbox"]
    pg.add_redact_annot(fitz.Rect(b[0] - 0.3, b[1] + 0.5, b[2] + 0.3, b[3] - 0.5), fill=False)
    pg.apply_redactions(images=fitz.PDF_REDACT_IMAGE_NONE,
                        graphics=fitz.PDF_REDACT_LINE_ART_REMOVE_IF_COVERED,
                        text=fitz.PDF_REDACT_TEXT_REMOVE)

    # --- dashed circles, then counts on top
    for c in circles:
        R = c["rect"]
        pg.draw_circle(_center(R), R.width / 2, color=STROKE, fill=FILL, width=c["stroke_w"], dashes=DASH)
    tw = fitz.TextWriter(pg.rect)
    for c in circles:
        s = c["count"]
        tw.append(s["origin"], s["text"], font=FONT_B, fontsize=s["size"])
    tw.write_text(pg, color=_rgb(circles[0]["count"]["color"]))

    # --- relabel inflammation (same origin, font, size, colour; second line one label-pitch below)
    x0, y0 = chronic["origin"]
    tw = fitz.TextWriter(pg.rect)
    tw.append((x0, y0), "Innate immunity / defense", font=FONT_R, fontsize=chronic["size"])
    tw.append((x0, y0 + pitch), "(inflammation analog)", font=FONT_R, fontsize=chronic["size"])
    tw.write_text(pg, color=_rgb(chronic["color"]))

    # --- footnote key, centred under the existing footnote
    fs = foot["size"]
    cx = (foot["bbox"][0] + foot["bbox"][2]) / 2
    base = foot["origin"][1] + 1.35 * fs
    r = 0.45 * fs
    parts = [("Limited or absent in post-mitotic adult ", FONT_R), ("C. elegans", FONT_I), (" soma", FONT_R)]
    tlen = sum(f.text_length(t, fs) for t, f in parts)
    gap = 0.45 * fs
    x = cx - (2 * r + gap + tlen) / 2
    pg.draw_circle((x + r, base - 0.36 * fs), r, color=STROKE, fill=FILL, width=0.45, dashes="[0.9 0.6] 0")
    x += 2 * r + gap
    tw = fitz.TextWriter(pg.rect)
    for t, f in parts:
        tw.append((x, base), t, font=f, fontsize=fs)
        x += f.text_length(t, fs)
    tw.write_text(pg, color=_rgb(foot["color"]))

    doc.save(out_path, garbage=3, deflate=True)
    return {"circles": [(c["label"], c["count"]["text"], [round(v, 2) for v in c["rect"]]) for c in circles],
            "relabel_origin": (round(x0, 2), round(y0, 2)), "pitch": round(pitch, 2),
            "footnote_baseline": round(base, 2), "crop_bottom": round(base + 0.3 * fs + 2.0, 2)}
