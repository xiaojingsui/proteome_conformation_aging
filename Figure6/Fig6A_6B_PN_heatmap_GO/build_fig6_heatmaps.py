"""Fig 6 conformation heatmaps: (A) all changed proteins, (B) PN members only.
Expects `prot` (protein-level table) in the calling namespace."""
import numpy as np, pandas as pd, matplotlib as mpl, matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, ListedColormap
from matplotlib.patches import Patch, Rectangle
from scipy.cluster.hierarchy import linkage, leaves_list

apply_figure_style(frame='none', font='Arial', sizes=(7, 7, 7))
plt.rcParams['svg.fonttype'] = 'none'

# ---------------- conventions ----------------
COND_ORDER = ['wt_d6', 'wt_d9', 'q24', 'q35', 'q40', 'ts_15', 'ts_25']
COND_LABEL = {'wt_d6': 'day 6', 'wt_d9': 'day 9', 'q24': 'Q24', 'q35': 'Q35', 'q40': 'Q40',
              'ts_15': 'myosin-ts 15 °C', 'ts_25': 'myosin-ts 25 °C'}
COND_ITALIC = {'q24', 'q35', 'q40', 'ts_15', 'ts_25'}
COND_SHORT = {**COND_LABEL, 'ts_15': 'ts 15 °C', 'ts_25': 'ts 25 °C'}  # column headers above heatmaps
COND_GROUPS = [(0, 1), (2, 4), (5, 6)]   # column index spans: aging | polyQ | ts
COND_COLOR = {'wt_d6': PHYSCHEM_PALETTE['annotation_pk_day6'], 'wt_d9': PHYSCHEM_PALETTE['annotation_pk_day9'],
              'q24': '#c8ecc8', 'q35': PHYSCHEM_PALETTE['annotation_pk_q35'], 'q40': PHYSCHEM_PALETTE['annotation_pk_q40'],
              'ts_15': PHYSCHEM_PALETTE['annotation_pk_myo_ts_15'], 'ts_25': PHYSCHEM_PALETTE['annotation_pk_myo_ts_25']}
# heat colours: BrBG positive half (identical hues to the previous BrBG vmin=-3/vmax=3 panels, values are |log2FC| >= 0)
brbg = plt.get_cmap('BrBG')
HEAT_CMAP = LinearSegmentedColormap.from_list('brbg_pos', brbg(np.linspace(0.5, 1.0, 256)))
VMIN, VMAX = 0, 3

BRANCH_ORDER = ['Ubiquitin Proteasome System', 'Autophagy-Lysosome Pathway', 'Translation', 'ER proteostasis',
                'Cytonuclear proteostasis', 'Nuclear proteostasis', 'Mitochondrial proteostasis',
                'Extracellular proteostasis', 'PN regulation']
BRANCH_SHORT = {'Ubiquitin Proteasome System': 'UPS', 'Autophagy-Lysosome Pathway': 'Autophagy-lysosome',
                'Translation': 'Translation', 'ER proteostasis': 'ER', 'Cytonuclear proteostasis': 'Cytonuclear',
                'Nuclear proteostasis': 'Nuclear', 'Mitochondrial proteostasis': 'Mitochondrial',
                'Extracellular proteostasis': 'Extracellular', 'PN regulation': 'PN regulation'}
BRANCH_COLOR = {'Ubiquitin Proteasome System': '#FFA500', 'Autophagy-Lysosome Pathway': '#00BFFF',
                'Translation': '#DC143C', 'ER proteostasis': '#708090', 'Cytonuclear proteostasis': '#7B2CBF',
                'Nuclear proteostasis': '#B8860B', 'Mitochondrial proteostasis': '#20B2AA',
                'Extracellular proteostasis': '#C0C0C0', 'PN regulation': '#4D4D4D'}

# specificity blocks (which stress family the protein changes in)
def spec_class(r):
    a = r['sig_in_wt_d6'] or r['sig_in_wt_d9']
    q = r['sig_in_q24'] or r['sig_in_q35'] or r['sig_in_q40']
    m = r['sig_in_ts_15'] or r['sig_in_ts_25']
    return {(1,0,0):'aging only', (0,1,0):'polyQ only', (0,0,1):'myosin-ts only',
            (1,1,0):'aging + polyQ', (1,0,1):'aging + myosin-ts', (0,1,1):'polyQ + myosin-ts',
            (1,1,1):'all three'}[(int(a),int(q),int(m))]
SPEC_ORDER = ['all three', 'aging + polyQ', 'aging + myosin-ts', 'polyQ + myosin-ts',
              'polyQ only', 'myosin-ts only', 'aging only']
SPEC_LABEL = {s: s.replace('myosin-ts', 'ts') for s in SPEC_ORDER}   # display names

def order_within(df):
    """hierarchical row order (average linkage, euclidean) on the 6 conditions; robust for n<3"""
    if len(df) < 3:
        return list(df.index)
    Z = linkage(df[COND_ORDER].fillna(0).values, method='average', metric='euclidean')
    return list(df.index[leaves_list(Z)])

def arrange(df):
    df = df.copy()
    df['spec'] = df.apply(spec_class, axis=1)
    order = []
    for s in SPEC_ORDER:
        sub = df[df['spec'] == s]
        order += order_within(sub)
    return df.loc[order]

def draw_cond_strip(ax, y0, h):
    for i, c in enumerate(COND_ORDER):
        ax.add_patch(Rectangle((i, y0), 1, h, color=COND_COLOR[c], clip_on=False, lw=0))

def draw_counts(ax, df, y_top, row_gap, pn_only, fontsize=7, names=True, name_rot=60):
    """print n significant per condition above the strip; rows: PN (and all when not pn_only); condition names above"""
    rows = [('PN', df[df['branch'] != 'non-pn'])] if pn_only else [('all', df), ('PN', df[df['branch'] != 'non-pn'])]
    if names:
        y_line = y_top - len(rows) * row_gap - 1.0 * row_gap       # group lines, ~3 pt clear of the counts (was 0.35)
        y_name = y_top - len(rows) * row_gap - 1.55 * row_gap      # names above the lines (was 0.9)
        for i0, i1 in COND_GROUPS:
            ax.plot([i0 + 0.12, i1 + 0.88], [y_line, y_line], color='0.3', lw=0.75, clip_on=False, solid_capstyle='butt')
        for i, c in enumerate(COND_ORDER):
            ax.text(i + 0.5, y_name, COND_SHORT[c], rotation=name_rot, ha='left', va='bottom',
                    rotation_mode='anchor', fontsize=fontsize, clip_on=False,
                    fontstyle='italic' if c in COND_ITALIC else 'normal')
    for k, (lab, d) in enumerate(rows):
        y = y_top - k * row_gap
        ax.text(-0.15, y, lab, ha='right', va='center', fontsize=fontsize, color='0.3', clip_on=False)
        for i, c in enumerate(COND_ORDER):
            ax.text(i + 0.5, y, f"{int(d['sig_in_' + c].sum())}", ha='center', va='center', fontsize=fontsize, clip_on=False)

def draw_heat(ax, mat):
    ax.imshow(mat, aspect='auto', cmap=HEAT_CMAP, vmin=VMIN, vmax=VMAX, interpolation='nearest',
              extent=(0, mat.shape[1], mat.shape[0], 0))
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_visible(False)

def cond_legend(ax, loc_xy, ncol=1):
    handles = [Patch(facecolor=COND_COLOR[c], label=COND_LABEL[c]) for c in COND_ORDER]
    leg = ax.legend(handles=handles, loc='upper left', bbox_to_anchor=loc_xy, frameon=False,
                    ncol=ncol, handlelength=1.0, handleheight=1.0, borderaxespad=0, labelspacing=0.35, columnspacing=1.0)
    for t in leg.get_texts():
        key = [c for c in COND_ORDER if COND_LABEL[c] == t.get_text()][0]
        if key in COND_ITALIC:
            t.set_fontstyle('italic')
    return leg

# =====================================================================
# Figure A: all changed proteins
# =====================================================================
def figure_all(prot, out_base, title='Protein conformation, all changed proteins', row_h=0.0035, min_h=4.5):
    df = arrange(prot)
    n = len(df)
    mat = df[COND_ORDER].astype(float).fillna(0).values
    fig_h = max(min_h, n * row_h + 0.6)
    fig = plt.figure(figsize=(4.5, fig_h))
    # axes: [left bracket area] heat | PN bar
    ax = fig.add_axes([0.29, 0.06, 0.36, 0.86])
    axb = fig.add_axes([0.655, 0.06, 0.022, 0.86])
    draw_heat(ax, mat)
    draw_cond_strip(ax, -n * 0.012, n * 0.012)
    pn_only = (df['branch'] != 'non-pn').all()
    draw_counts(ax, df, -n * 0.022, n * 0.011, pn_only)
    # PN branch side bar
    branches = df['branch'].values
    for i, b in enumerate(branches):
        if b != 'non-pn':
            axb.add_patch(Rectangle((0, i), 1, 1, color=BRANCH_COLOR[b], lw=0))
    axb.set_xlim(0, 1); axb.set_ylim(n, 0); axb.set_xticks([]); axb.set_yticks([])
    for s in axb.spines.values(): s.set_visible(False)
    axb.text(0.5, -n * 0.005, 'PN', ha='center', va='bottom', fontsize=7, rotation=0)
    # specificity brackets on the left
    specs = df['spec'].values
    start = 0
    for s in SPEC_ORDER:
        idx = np.where(specs == s)[0]
        if len(idx) == 0: continue
        y0, y1 = idx[0], idx[-1] + 1
        ax.plot([-0.25, -0.25], [y0 + 0.15, y1 - 0.15], color='0.25', lw=1.0, clip_on=False, solid_capstyle='butt')
        for yy in (y0 + 0.15, y1 - 0.15):   # bracket end ticks, pointing outward (toward labels)
            ax.plot([-0.25, -0.42], [yy, yy], color='0.25', lw=1.0, clip_on=False, solid_capstyle='butt')
        ax.text(-0.52, (y0 + y1) / 2, f'{SPEC_LABEL[s]} (n={len(idx)})', ha='right', va='center', fontsize=7, clip_on=False)
    ax.set_xlim(0, len(COND_ORDER)); ax.set_ylim(n, 0)
    ax.set_title(f'{title} (N={n:,})', loc='left', pad=70 if pn_only else 78, fontsize=7)
    # colourbar
    cax = fig.add_axes([0.725, 0.06, 0.02, 0.18])
    sm = mpl.cm.ScalarMappable(cmap=HEAT_CMAP, norm=mpl.colors.Normalize(VMIN, VMAX))
    cb = fig.colorbar(sm, cax=cax); cb.set_ticks([0, 1, 2, 3]); cb.outline.set_linewidth(0.5)
    cax.tick_params(length=2, width=0.5, labelsize=7)
    cax.set_title('|log2 FC|\nconformation', fontsize=7, loc='left', pad=8)
    cond_legend(ax, (1.25, 1.0))
    # PN branch legend
    hb = [Patch(facecolor=BRANCH_COLOR[b], label=BRANCH_SHORT[b]) for b in BRANCH_ORDER if b in set(branches)]
    lb = axb.legend(handles=hb, loc='upper left', bbox_to_anchor=(3.0, 0.78), frameon=False,
                    handlelength=1.0, handleheight=1.0, borderaxespad=0, labelspacing=0.35, title='PN branch')
    lb.get_title().set_fontsize(6)
    fig.savefig(out_base + '.png', dpi=300); fig.savefig(out_base + '.svg')
    return fig, df

# =====================================================================
# Figure B: PN members only, labelled, multi-column
# =====================================================================
def figure_pn(prot, out_base, ncol=5, row_h=0.09):
    df = prot[prot['branch'] != 'non-pn'].copy()
    df['branch'] = pd.Categorical(df['branch'], BRANCH_ORDER, ordered=True)
    parts = [arrange(df[df['branch'] == b]) for b in BRANCH_ORDER if (df['branch'] == b).any()]
    df = pd.concat(parts)
    n = len(df)
    # display items: header rows between branches + protein rows
    items = []
    for b in BRANCH_ORDER:
        sub = df[df['branch'] == b]
        if sub.empty: continue
        items.append(('hdr', b, len(sub)))
        items += [('row', pid, b) for pid in sub.index]
    total = len(items)
    rows_per = int(np.ceil(total / ncol))
    # greedy chunking; never end a column with a header, never start one with a lone header at the very end
    chunks, i = [], 0
    while i < total:
        j = min(i + rows_per, total)
        if j < total and items[j - 1][0] == 'hdr': j -= 1
        chunks.append(items[i:j]); i = j
    rows_per = max(len(c) for c in chunks)
    heat_w, bar_w, lab_w, gap = 0.13 * len(COND_ORDER), 0.08, 0.95, 0.25
    col_w = lab_w + bar_w + heat_w + gap
    fig_w = ncol * col_w + 0.3
    fig_h = rows_per * row_h + 1.25
    fig = plt.figure(figsize=(fig_w, fig_h))
    top_frac = 1 - 0.9 / fig_h
    h_frac = rows_per * row_h / fig_h
    cmap = HEAT_CMAP.copy(); cmap.set_bad((0, 0, 0, 0))
    first_ax = None
    for k, ch in enumerate(chunks):
        m = len(ch)
        mat = np.full((m, len(COND_ORDER)), np.nan)
        labels = [''] * m
        for r, it in enumerate(ch):
            if it[0] == 'row':
                mat[r] = df.loc[it[1], COND_ORDER].astype(float).fillna(0).values
                labels[r] = str(df.loc[it[1], 'genesymbol_clean']).upper()
        x0 = (0.15 + k * col_w + lab_w + bar_w) / fig_w
        hh = h_frac * m / rows_per
        ax = fig.add_axes([x0, top_frac - hh, heat_w / fig_w, hh])
        axb = fig.add_axes([(0.15 + k * col_w + lab_w) / fig_w, top_frac - hh, bar_w / fig_w, hh])
        ax.imshow(np.ma.masked_invalid(mat), aspect='auto', cmap=cmap, vmin=VMIN, vmax=VMAX,
                  interpolation='nearest', extent=(0, len(COND_ORDER), m, 0))
        ax.set_xticks([]); ax.set_xlim(0, len(COND_ORDER)); ax.set_ylim(m, 0)
        for s in ax.spines.values(): s.set_visible(False)
        draw_cond_strip(ax, -1.0, 0.8)
        if k == 0:
            draw_counts(ax, df, -1.9, 1.0, True, names=False)
        ax.set_yticks([r + 0.5 for r in range(m) if labels[r]])
        ax.set_yticklabels([l for l in labels if l], fontsize=7)
        ax.yaxis.set_ticks_position('left'); ax.tick_params(axis='y', length=0, pad=bar_w * 72 + 2)
        axb.set_xlim(0, 1); axb.set_ylim(m, 0); axb.set_xticks([]); axb.set_yticks([]); axb.patch.set_visible(False)
        for s in axb.spines.values(): s.set_visible(False)
        for r, it in enumerate(ch):
            if it[0] == 'row':
                axb.add_patch(Rectangle((0, r), 1, 1, color=BRANCH_COLOR[it[2]], lw=0))
            else:
                cont = ' (cont.)' if (k > 0 and r == 0 and ch[0][1] == chunks[k-1][-1][2]) else ''
                ax.annotate(f"{BRANCH_SHORT[it[1]]}{cont}", xy=(0, r + 0.55), xytext=(-(bar_w * 72 + 2), 0),
                            textcoords='offset points', ha='right', va='center', fontsize=7, fontweight='bold',
                            color=BRANCH_COLOR[it[1]], clip_on=False, annotation_clip=False)
        if first_ax is None: first_ax = ax
    fig.text(0.15 / fig_w, 1 - 0.12 / fig_h, f'Protein conformation, proteostasis-network proteins (N={n})',
             ha='left', va='top', fontsize=7)
    cond_legend(first_ax, (-(lab_w + bar_w) / heat_w, 1 + 0.55 / (rows_per * row_h)), ncol=3)
    cax = fig.add_axes([(0.15 + (ncol - 0.9) * col_w) / fig_w, 1 - 0.55 / fig_h, 0.9 / fig_w, 0.1 / fig_h])
    sm = mpl.cm.ScalarMappable(cmap=HEAT_CMAP, norm=mpl.colors.Normalize(VMIN, VMAX))
    cb = fig.colorbar(sm, cax=cax, orientation='horizontal'); cb.set_ticks([0, 1, 2, 3]); cb.outline.set_linewidth(0.5)
    cax.tick_params(length=2, width=0.5, labelsize=7)
    cax.set_title('|log2 FC| conformation', fontsize=7, loc='left', pad=2)
    fig.savefig(out_base + '.png', dpi=300); fig.savefig(out_base + '.svg')
    return fig, df


def figure_pn_compact(prot, out_base):
    """PN members only, same single-column layout as figure_all"""
    pn = prot[prot['branch'] != 'non-pn']
    return figure_all(pn, out_base, title='Protein conformation, proteostasis-network proteins', row_h=0.013, min_h=6.5)


def heatmap_into(fig, rect, df, title, fontsize_lab=7):
    """draw the block heatmap (as in figure_all) into a fig-fraction rect [x0, y0, w, h]; returns (ax, axb).
    df must already be arranged (has 'spec')."""
    x0, y0, w, h = rect
    n = len(df); nc = len(COND_ORDER)
    heat_w = w * 0.80; bar_w = w * 0.06
    ax = fig.add_axes([x0, y0, heat_w, h]); axb = fig.add_axes([x0 + heat_w + w * 0.02, y0, bar_w, h])
    draw_heat(ax, df[COND_ORDER].astype(float).fillna(0).values)
    draw_cond_strip(ax, -n * 0.012, n * 0.012)
    pn_only = (df['branch'] != 'non-pn').all()
    draw_counts(ax, df, -n * 0.024, n * 0.013, pn_only)
    for i, b in enumerate(df['branch'].values):
        if b != 'non-pn': axb.add_patch(Rectangle((0, i), 1, 1, color=BRANCH_COLOR[b], lw=0))
    axb.set_xlim(0, 1); axb.set_ylim(n, 0); axb.set_xticks([]); axb.set_yticks([])
    for s in axb.spines.values(): s.set_visible(False)
    axb.text(0.5, -n * 0.005, 'PN', ha='center', va='bottom', fontsize=fontsize_lab)
    specs = df['spec'].values
    for s in SPEC_ORDER:
        idx = np.where(specs == s)[0]
        if len(idx) == 0: continue
        yy0, yy1 = idx[0], idx[-1] + 1
        ax.plot([-0.25, -0.25], [yy0 + 0.15, yy1 - 0.15], color='0.25', lw=1.0, clip_on=False, solid_capstyle='butt')
        for yy in (yy0 + 0.15, yy1 - 0.15):   # bracket end ticks, pointing outward (toward labels)
            ax.plot([-0.25, -0.42], [yy, yy], color='0.25', lw=1.0, clip_on=False, solid_capstyle='butt')
        ax.text(-0.52, (yy0 + yy1) / 2, f'{SPEC_LABEL[s]} ({len(idx)})', ha='right', va='center', fontsize=fontsize_lab, clip_on=False)
    ax.set_xlim(0, nc); ax.set_ylim(n, 0)
    ax.set_title(f'{title} (N={n:,})', loc='left', pad=66 if pn_only else 74, fontsize=7)
    return ax, axb
