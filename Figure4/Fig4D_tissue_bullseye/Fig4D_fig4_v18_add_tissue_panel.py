"""Fig 4D: tissue-specific conformational change in polyQ animals (Q24/Q35/Q40 vs WT, day 1), in the bullseye
format of Fig 1G with the Fig 4 Q24/Q35/Q40 teal palette.

Input: fig4D_tissue_polyQ_input_proteins.csv = 451 PK-quantified tissue-specific proteins
(Kaletsky et al. 2018 lists; muscle/hypodermis/intestine/neuron) exported from
helper_20261012_polyQ_myosin_ts_vsWT_pk_Tissue_specific_bullseye_enrichment.ipynb
(protein changed = >=1 PK peptide, adj. p <= 0.05, |TO-corrected log2FC| >= 1 vs N2 day 1, 20 C).
Output: fig4D_tissue_bullseye.{pdf,svg,png}.

The last section of the script is page composition (panel placement and lettering with pymupdf). It needs the
Illustrator file of the figure, which is not part of this repository, and is not required to draw the panel.
"""
import numpy as np, pandas as pd, matplotlib as mpl, matplotlib.pyplot as plt, matplotlib.patches as mpatches
import pymupdf

# ---- drawing functions (from helper_20261012_polyQ_myosin_ts_vsWT_pk_Tissue_specific_bullseye_enrichment.ipynb, cell 2) ----
"""Tissue-specific conformational change, polyQ (Q24/Q35/Q40) and myosin-ts (15/25 C) vs WT.
Bullseye recipe = Fig 1 aging panel (20260313_..._PK_tissue-specific.ipynb, cell 39):
inner ring = tissue (wedge angle proportional to n tissue-specific proteins with PK peptides),
each outer ring = fraction of that tissue's proteins with >=1 PK peptide at adj.p<=0.05 and
|corrected log2FC|>=1. Changes vs Fig 1 code: fixed tissue order (muscle, hypodermis, intestine,
neuron = Fig 1 order) so polyQ and myosin-ts wedges sit in the same place; tick labels placed
outside the outer ring with side-aware alignment (fixes the hypodermis label overlap); figure
size scaled with ring count so ring thickness is identical to Fig 1 (2 rings = 1 x 1 in).
"""
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

mpl.rcParams['svg.fonttype'] = 'none'
mpl.rcParams['font.family'] = 'Arial'
mpl.rcParams['font.size'] = 7

TISSUE_ORDER = ['muscle', 'hypodermis', 'intestine', 'neuron']
TISSUE_COLORS = {'muscle': '#FFA500', 'neuron': '#00BFFF', 'intestine': '#DC143C', 'hypodermis': '#708090'}
LW = 0.75
LAYER = 0.75


def bullseye_size(n_rings, base=1.0):
    """Axes size (in) so ring thickness matches Fig 1 (2 rings at 1 x 1 in)."""
    return base * (1 + n_rings * LAYER) / (1 + 2 * LAYER)


def draw_bullseye(ax, prot, cols, colors, labels, legend=True, legend_anchor=(1.02, 1.0)):
    """cols: inner -> outer ring order. Returns rows (tissue, col, n_sig, n, frac)."""
    df = prot[prot['tissue'].isin(TISSUE_ORDER)]
    counts = df['tissue'].value_counts().reindex(TISSUE_ORDER)
    angles = counts.values / counts.values.sum() * 2 * np.pi
    starts = np.cumsum(np.insert(angles[:-1], 0, 0))
    radii = np.linspace(1, 1 + len(cols) * LAYER, len(cols) + 1)
    table = []
    for t, a0, w in zip(TISSUE_ORDER, starts, angles):
        dt = df[df['tissue'] == t]
        for j, c in enumerate(cols):
            r0, r1 = radii[j], radii[j + 1]
            ft = dt[c].sum() / len(dt)
            table.append((t, c, int(dt[c].sum()), int(len(dt)), ft))
            ax.bar(a0, r1 - r0, width=w * ft, bottom=r0, color=colors[c], edgecolor='black', linewidth=LW, align='edge')
            ax.bar(a0 + w * ft, r1 - r0, width=w * (1 - ft), bottom=r0, color='white', edgecolor='black', linewidth=LW, align='edge')
        ax.bar(a0, LAYER, width=w, bottom=radii[0] - LAYER, color=TISSUE_COLORS[t], edgecolor='black', linewidth=LW, align='edge')
    ax.add_artist(plt.Circle((0, 0), radius=radii[0] - LAYER, transform=ax.transData._b,
                             color='white', ec='black', linewidth=LW, zorder=10))
    ax.set_ylim(0, radii[-1])
    ax.set_xticks([]); ax.set_yticks([])
    ax.spines['polar'].set_linewidth(LW)
    ax.grid(False)
    # tissue labels outside the outer ring, aligned away from the disc
    for t, a0, w, n in zip(TISSUE_ORDER, starts, angles, counts.values):
        th = a0 + w / 2
        cx, sy = np.cos(th), np.sin(th)
        ha = 'left' if cx > 0.25 else ('right' if cx < -0.25 else 'center')
        va = 'bottom' if sy > 0.5 else ('top' if sy < -0.5 else 'center')
        ax.text(th, radii[-1] * 1.10, f'{t}\n({n})', ha=ha, va=va, fontsize=7, linespacing=1.0)
    if legend:
        patches = [mpatches.Patch(facecolor=colors[c], edgecolor='black', linewidth=LW, label=labels[c]) for c in cols[::-1]]
        leg = ax.legend(handles=patches, loc='upper left', bbox_to_anchor=legend_anchor, frameon=False, fontsize=7,
                        handlelength=1.2, handleheight=0.8, borderaxespad=0, labelspacing=0.3, handletextpad=0.4)
        for txt in leg.get_texts():
            txt.set_fontstyle('italic')
    return table


def stars(q):
    return '***' if q < 0.001 else '**' if q < 0.01 else '*' if q < 0.05 else ''


def draw_enrichment(ax, stats, cond_keys, cond_colors, cond_labels, rows, row_labels, row_tissue,
                    legend=True, xmax=4.0):
    """Horizontal grouped bars: fold over proteome-wide changed rate, BH-q stars at bar ends."""
    bh = 0.15
    offs = np.array([0, 1, 2, 3.35, 4.35]) * bh          # small gap between polyQ and myosin-ts bars
    offs = offs - offs.mean()
    yt = []
    for i, r in enumerate(rows):
        y0 = i
        yt.append(y0)
        for k, o in zip(cond_keys, offs):
            s = stats[(stats.key == k) & (stats.tissue == r)].iloc[0]
            y = y0 + o
            v = s.fold_over_proteome
            ax.barh(y, v, height=bh * 0.92, color=cond_colors[k], edgecolor='black', linewidth=0.5)
            if v == 0:   # visible stub for a zero-valued bar (count stated in caption)
                ax.barh(y, 0.05, height=bh * 0.92, color=cond_colors[k], edgecolor='black', linewidth=0.5)
            st = stars(s.fisher_q_BH)
            if st:
                ax.text(v + 0.06, y, st, va='center', ha='left', fontsize=6, linespacing=0)
        # tissue colour strip (threads the bullseye inner-ring colours)
        ax.add_patch(mpatches.Rectangle((-0.045, y0 + offs[0] - bh / 2), 0.03, offs[-1] - offs[0] + bh,
                                        transform=ax.get_yaxis_transform(), color=TISSUE_COLORS[row_tissue[r]],
                                        clip_on=False, lw=0, hatch=None))
    ax.axvline(1, color='0.4', lw=0.75, ls=(0, (3, 2)), zorder=0)
    ax.text(1.0, -0.62, 'proteome-wide\nrate', ha='center', va='bottom', fontsize=6, color='0.3', linespacing=1.0)
    ax.set_yticks(yt)
    ax.set_yticklabels([row_labels[r] for r in rows], fontsize=7)
    ax.tick_params(axis='y', length=0, pad=6)
    ax.set_ylim(len(rows) - 0.5, -0.65)
    ax.set_xlim(0, xmax)
    ax.set_xticks(np.arange(0, xmax + 0.01, 1))
    ax.set_xlabel('Fold over proteome-wide\nchanged fraction', fontsize=7)
    for s in ['top', 'right']:
        ax.spines[s].set_visible(False)
    for s in ['left', 'bottom']:
        ax.spines[s].set_linewidth(LW)
    ax.tick_params(axis='x', direction='out', length=2, width=LW, labelsize=7)
    if legend:
        patches = [mpatches.Patch(facecolor=cond_colors[k], edgecolor='black', linewidth=0.5, label=cond_labels[k]) for k in cond_keys]
        leg = ax.legend(handles=patches, loc='lower right', frameon=False, fontsize=7, handlelength=1.0,
                        handleheight=0.7, borderaxespad=0.1, labelspacing=0.25, handletextpad=0.4)
        for txt in leg.get_texts():
            txt.set_fontstyle('italic')


# ---- Fig 4 styling ----
mpl.rcParams.update({'pdf.fonttype': 42, 'svg.fonttype': 'none', 'font.family': 'Arial',
                     'font.size': 7, 'text.color': '#262626'})
colQ = {'sig_q24_d1': '#B4CBCC', 'sig_q35_d1': '#72A19F', 'sig_q40_d1': '#446C6B'}   # Fig 4B fills
labQ = {'sig_q24_d1': 'Q24', 'sig_q35_d1': 'Q35', 'sig_q40_d1': 'Q40'}
prot = pd.read_csv('fig4D_tissue_polyQ_input_proteins.csv')

DY = 14                                   # extra row-2 height (pt)
PW, PH = 187 / 72, (128 + DY) / 72        # slot of old 4D (in)
s_in = bullseye_size(3); s_pt = s_in * 72 # 1.3-in disc = Fig 1G ring thickness
ax_x_pt, cy_top = 44, 68
ax_y_pt = (PH * 72 - cy_top) - s_pt / 2
fig = plt.figure(figsize=(PW, PH))
ax = fig.add_axes([ax_x_pt / 72 / PW, ax_y_pt / 72 / PH, s_in / PW, s_in / PH], polar=True)
draw_bullseye(ax, prot, list(colQ), colQ, labQ, legend=True,
              legend_anchor=((146 - ax_x_pt) / s_pt, (PH * 72 - 3 - ax_y_pt) / s_pt))
for t in ax.get_legend().get_texts():
    t.set_fontstyle('normal')
for ext in ['pdf', 'svg', 'png']:
    fig.savefig(f'fig4D_tissue_bullseye.{ext}', dpi=600 if ext == 'png' else None)

# ---- page composition: insert the panel into the figure page (requires the Illustrator file, not included) ----
SRC_AI = 'Fig 4_v17.ai'
src = pymupdf.open(SRC_AI); sp = src[0]; W0, H0 = sp.rect.width, sp.rect.height
letters = {}
for b in sp.get_text('dict')['blocks']:
    for l in b.get('lines', []):
        for s in l['spans']:
            if s['text'].strip() in list('ABCDEFG') and abs(s['size'] - 12) < 0.1:
                letters[s['text'].strip()] = (pymupdf.Rect(s['bbox']), pymupdf.Point(s['origin']))
for r, _ in letters.values():          # remove old 12-pt panel letters (text only)
    sp.add_redact_annot(pymupdf.Rect(r.x0 + .5, r.y0 + 2, r.x1 - .5, r.y1 - 2))
sp.apply_redactions(images=pymupdf.PDF_REDACT_IMAGE_NONE, graphics=pymupdf.PDF_REDACT_LINE_ART_NONE,
                    text=pymupdf.PDF_REDACT_TEXT_REMOVE)
dC = letters['C'][1] - letters['D'][1]
place = [((0, 0, 293, 106), (0, 0)),          # A + B
         ((0, 106, 188, 234), (dC.x, dC.y)),  # Venn -> C slot
         ((188, 106, W0, 241), (0, 0)),       # E + F (keeps the -log10(FDR) label)
         ((0, 241, W0, H0), (0, DY))]         # G
out = pymupdf.open(); pg = out.new_page(width=W0, height=H0 + DY)
for clip, (dx, dy) in place:
    c = pymupdf.Rect(clip)
    pg.show_pdf_page(pymupdf.Rect(c.x0 + dx, c.y0 + dy, c.x1 + dx, c.y1 + dy), src, 0, clip=c)
pg.show_pdf_page(pymupdf.Rect(0, 106, 187, 106 + 128 + DY), pymupdf.open('fig4D_tissue_bullseye.pdf'), 0)
newpos = {k: letters[k][1] for k in 'ABCDEF'}; newpos['G'] = letters['G'][1] + (0, DY)
for k, p in newpos.items():
    pg.insert_text(p, k, fontsize=12, fontname='ArialMT',
                   fontfile='/System/Library/Fonts/Supplemental/Arial.ttf', color=(0, 0, 0))
out.save('Fig4_v18_tissue_draft.pdf', garbage=3, deflate=True)
out[0].get_pixmap(dpi=300).save('Fig4_v18_tissue_draft.png')
