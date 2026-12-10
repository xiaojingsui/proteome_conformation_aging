# lip_site_track_panel.py

Drawing functions for LiP-MS site-track panels: a PK-accessibility strip over annotated site tracks (with hit/total counts) over a segmented domain bar that carries the residue axis. `hsp90_style_panel()` draws a single protein (the DAF-21/HSP90 panel format); `grid_block()` draws one subunit of a multi-subunit grid (TRiC/CCT, proteasome, ribosome).

## Panel layout

1. **PK-accessibility strip** — one filled bar per FDR-significant peptide, drawn at its residue span; height = protection, log2(d9/d1).
2. **Site tracks** — one row per annotated site set, one tick per site residue, coloured by the peptide that covers it. The right gutter shows `hits/total`.
3. **Domain bar** — segmented boxes on a pale full-length backbone, carrying the residue axis; axis title with the species name in italics; legend at the foot.

`hsp90_style_panel(...)` writes `<out>.png` (600 dpi) and `<out>.svg` (editable text) and returns `(fig, width_in, height_in)`.

## Sign convention

The plotted value is **protection**, not the raw log2 ratio:

```
pk_accessibility_change = log2        for semi-tryptic (PK-generated) peptides
                        = -log2       for fully tryptic peptides
protection (plotted)    = -pk_accessibility_change
```

A semi-tryptic peptide with a raw log2 of +2.5 is plotted at −2.5 and is **exposed** (cyan); a fully tryptic peptide with a raw log2 of +2.5 is plotted at +2.5 and is **protected** (purple). The `peps` frame is built as `value = -pk_accessibility_change`.

## Usage

```python
peps = df[["start", "end"]].assign(value=-df.pk_accessibility_change)
tracks = [("T1 site", [463, ..., 541]), ("disp >=10 A", [...])]   # top to bottom
domains = [("NTD", 2, 224, "#b8b8b8"), ("", 225, 243, "#6b6b6b")]  # "" = unlabelled

fig, w, h = hsp90_style_panel(
    "rpn-1", "RPN-1 residue", 981, peps, tracks, domains, "Fig_RPN1",
    FW=2.8, FS=6.0, sig=0.95, guides=False,
    yticks=[1, 0, -1, -2], ylim=(-2.75, 1.5), unit_in=0.08,
    leg=("protected (FDR < 0.05)", "exposed (FDR < 0.05)", "not significant"),
    hdr="sites in a\nchanged peptide")
```

Main arguments:

- `sig` — |protection| above which a peptide is coloured and counted (`1.0` = 2-fold). The legend (`leg`) and gutter header (`hdr`) should state the same threshold.
- `unit_in` — inches per log2 unit (default 0.08). The strip height is derived from the data range at this scale, so bar heights are comparable across panels drawn with the same value.
- `guides` — dashed reference lines at ±`sig`.
- `FW` — figure width in inches; the plotting span is 80 % of `FW - 1.34`.
- `trk_bar_pt`, `dom_bar_pt` — absolute bar heights in points (4.8282 and 4.2768).
- Type sizes: `FS=5.0` for ticks, track labels, counts, legend and axis title; `dlab_fs=4.4` for the domain-bar labels.
- Text is written without mathtext so that it remains editable as plain strings in the SVG; the subscript in "Log₂" is the literal character U+2082.

## Multi-protein grids

`grid_block(fig, Lp, peps, tracks, domains, x0, ytop, W, FW, FH, gene, gx=, hdr=, ...)` draws one subunit into an existing figure at an origin given in inches and returns the bottom y. It wraps `panel_block` with the following conventions:

- Tick numbers on every strip; a two-line axis title "Log₂ / (d9/d1)" per strip (`ylab_dx` sets its distance from the axis).
- Data-driven y range (`yaxis_auto`): each strip spans 0 to its own extreme on each side that has data, with integer ticks, at `unit_in=0.08` per log2 unit; `ylim=`/`yticks=` force a common range.
- Subunit name in bold (`gene_fs`, 6.0 pt) in the left gutter at `gx` (default `x0 - 0.64`).
- The gutter header `hdr` ("sites passing 2-fold") sits above the first count; it is passed for the first block of each column only.
- Every domain label is drawn inside its box; the label is stepped down from 4.4 pt in 0.2 pt increments until it fits, to a minimum of `dlab_min_fs` (2.4 pt); `dlab_drop=True` omits labels that do not fit.
- The zero line (0.4 pt) is drawn with `clip_on=False` so that it has the same thickness on every strip.
- Strip-to-track gap `g1=0.06` in (single panels use 0.01).
- Page width 5.6 in for two columns, x-origins 0.78 and 3.78 in, plot span `0.80 * (2.8 - 0.90 - 0.44)` = 1.168 in per column.

`block_h(n_tracks, peps, ylim, unit_in, n_dom=1)` returns the height of a block for page layout, `rc_arial(FS)` sets the shared rcParams, and `text_collisions(fig)` lists overlaps between axis titles or module headers and any other text. `domains` may be a list of lists (one domain bar per row) for proteins whose annotated domains overlap; the bottom bar carries the residue axis. `panel_block(...)` is the low-level primitive.

## Conventions

- Site tracks are separate rows; all site residues are drawn, whether or not a detected peptide covers them (uncovered residues are grey), and denominators count the full site.
- Domain annotation uses InterPro entries of type `domain`, except for the curated boundaries below. Linker segments are drawn darker and unlabelled.
- A protein without residue-level site annotation is drawn as strip and domain bar only.

## Curated domain boundaries (*C. elegans* numbering)

| Protein | Segments |
|---|---|
| rpn-1 (981) | NTD 44-340 + toroid 345-632 + toroid 716-868 + CTD 919-972 |
| rpn-13 (406) | PRU 13-131 + DEUBAD 239-346 |
| rad-23 (323) | UBL 3-80 + UBA 127-167 + UBA 270-320 |
| daf-21 (702) | NTD 2-224 + linker 225-243 + MD 244-497 + linker 498-526 + CTD 527-702 |

The DAF-21 boundaries are the human HSP90AA1 definitions (NTD 9-236, charged linker 237-272, MD 273-527, MD-CTD linker 528-556, CTD 557-732) mapped by BLOSUM62 pairwise alignment of P07900 against Q18688.
