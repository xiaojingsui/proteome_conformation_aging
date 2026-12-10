"""
Fig 5I - PK accessibility (log2 myosin-ts/WT) along the HSP-16.48 sequence at 15 C and 25 C with functional-site tracks (beta4/beta8 I-X-I pocket, beta6+7 dimer interface, C-terminal I-X-I motif) and NTR/ACD/CTR domain bar.
Output: Fig_HSP16-48_myosinTS_2strip_noConflict.svg/.png + counts_HSP16-48_myosinTS_2strip_noConflict.csv
Paths of the form <INPUT_DIR>/... refer to the input files of this step (structure files downloaded
from the RCSB PDB and outputs of the preceding steps; see the README of this figure folder).
"""
import shutil, subprocess, numpy as np, pandas as pd, matplotlib
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.patheffects as pe
from matplotlib.collections import PatchCollection
from pathlib import Path
import re, math

shutil.copy('inputs/shsp_peptides_myosin_ts.csv', 'shsp_peptides_myosin_ts.csv')
shutil.copy('inputs/HSP16_functional_sites_consensus.csv', 'HSP16_functional_sites_consensus.csv')
shutil.copy('inputs/HSP16_functional_sites_from_SIP1_4YDZ.csv', 'HSP16_functional_sites_from_SIP1_4YDZ.csv')

# ── house style ──────────────────────────────────────────────────────────────
matplotlib.rcParams.update({
    'font.family': 'Arial', 'font.size': 5, 'axes.linewidth': 0.75,
    'xtick.major.width': 0.75, 'ytick.major.width': 0.75,
    'xtick.major.size': 2, 'ytick.major.size': 2,
    'svg.fonttype': 'none', 'pdf.fonttype': 42,
})
COL_PROT = '#7B3294'   # purple  = less PK-accessible / protected
COL_EXP  = '#00aeef'   # cyan    = more PK-accessible / exposed
COL_NS   = '#bdbdbd'

def _bar_color(v):
    return COL_PROT if v > 0 else COL_EXP

def _site_color(residue, pep_df):
    """Color a site residue by the peptide that covers it (if significant)."""
    covering = pep_df[(pep_df.start <= residue) & (pep_df.end >= residue)]
    if covering.empty:
        return COL_NS
    best = covering.loc[covering.value.abs().idxmax()]
    return _bar_color(best.value)

def pair_text_collisions(fig):
    """Return list of (label, label) pairs whose bboxes overlap — empty = no collisions."""
    fig.canvas.draw()
    texts = [t for ax in fig.axes for t in ax.texts]
    bbs = []
    for t in texts:
        try:
            bb = t.get_window_extent()
            bbs.append((t.get_text(), bb))
        except Exception:
            pass
    collisions = []
    for i in range(len(bbs)):
        for j in range(i+1, len(bbs)):
            if bbs[i][1].overlaps(bbs[j][1]):
                collisions.append((bbs[i][0], bbs[j][0]))
    return collisions

def pair_grid(grid, P, TRKc, DOM, LEN, fname, title, labels, colors, xlab, note, gene_names):
    """
    Draw a paired two-strip LiP site-track panel.

    grid  : list of (row_idx, section_label, None, [gene, ...])
    P     : {gene: [pep_df_tag0, pep_df_tag1, ...]}   (noConflict collapsed)
    TRKc  : {gene: [(track_name, [site_residues]), ...]}
    DOM   : {gene: [(label, start, end, color), ...]}
    LEN   : {gene: int}  protein length
    labels: [str, ...]   one per tag  (strip labels)
    colors: [str, ...]   one per tag  (label text color)
    Returns (fig, counts_list, (w_in, h_in), small_domains)
    """
    STRIP_H   = 0.08        # inches per log2 unit in PK strip
    LOG2_MAX  = 6.0
    STRIP_SPAN = LOG2_MAX * 2 * STRIP_H   # total strip height in inches
    TRACK_H   = 0.055       # height per site-track row
    DOM_H     = 0.10        # domain bar height
    AXIS_H    = 0.18        # x-axis + label
    GAP       = 0.04        # between sections
    LGAP      = 0.06        # left margin for gene label
    RMAR      = 0.55        # right gutter for hits/total
    LMAR      = 0.70        # left margin
    TOP_PAD   = 0.30        # title area
    BOT_PAD   = 0.55        # note area
    n_tags    = len(labels)

    # collect all genes in order
    all_genes = []
    for _, _, _, gs in grid:
        all_genes.extend(gs)

    # pre-compute heights per gene
    def gene_height(g):
        n_trk = len(TRKc[g])
        return (STRIP_SPAN * n_tags + GAP * (n_tags - 1) +   # strips
                TRACK_H * n_trk * n_tags +                    # site tracks (per tag)
                DOM_H + AXIS_H + GAP * 3)

    total_h = TOP_PAD + BOT_PAD + sum(gene_height(g) + GAP for g in all_genes)
    fig_w   = 2.6   # inches
    fig_h   = max(total_h, 1.5)

    fig = plt.figure(figsize=(fig_w, fig_h))

    counts_list = []
    small_domains = []

    y_cursor = fig_h - TOP_PAD   # inches from top, working downward

    # title
    fig.text(LMAR / fig_w, y_cursor / fig_h, title,
             ha='left', va='top', fontsize=6, fontweight='bold',
             transform=fig.transFigure)

    for _, sec_label, _, genes in grid:
        for g in genes:
            prot_len = LEN[g]
            gh = gene_height(g)
            # gene name
            y_top = y_cursor
            fig.text(LMAR / fig_w, (y_cursor - 0.03) / fig_h,
                     f'$\\it{{{gene_names[g].replace("-","\\u2011")}}}$',
                     ha='left', va='top', fontsize=6, fontweight='bold',
                     transform=fig.transFigure)
            y_cursor -= 0.08

            # ── two PK strips ──────────────────────────────────────────────
            for ti, (tag_label, tag_color) in enumerate(zip(labels, colors)):
                ax_h_frac = STRIP_SPAN / fig_h
                ax_y_frac = (y_cursor - STRIP_SPAN) / fig_h
                ax = fig.add_axes([LMAR / fig_w, ax_y_frac,
                                   (fig_w - LMAR - RMAR) / fig_w, ax_h_frac])
                ax.set_xlim(0, prot_len)
                ax.set_ylim(-LOG2_MAX, LOG2_MAX)
                ax.axhline(0, color='k', lw=0.4, zorder=1)
                ax.set_yticks([-4, -2, 0, 2, 4])
                ax.set_yticklabels(['-4', '-2', '0', '2', '4'], fontsize=4)
                ax.tick_params(axis='x', bottom=False, labelbottom=False)
                ax.spines['top'].set_visible(False)
                ax.spines['right'].set_visible(False)
                ax.spines['bottom'].set_visible(False)
                # strip label
                ax.text(-0.02, 0.5, tag_label, transform=ax.transAxes,
                        ha='right', va='center', fontsize=4.5, color=tag_color,
                        rotation=90)
                # draw bars
                pep_df = P[g][ti]
                for _, row in pep_df.iterrows():
                    ax.barh(0, row.end - row.start, height=row.value,
                            left=row.start, align='edge',
                            color=_bar_color(row.value), lw=0, zorder=2)
                y_cursor -= STRIP_SPAN + GAP

            # ── site tracks ────────────────────────────────────────────────
            # merged pep for coloring sites: use tag0 as primary, tag1 secondary
            for trk_name, sites in TRKc[g]:
                n_hit = []
                for ti in range(n_tags):
                    pep_df = P[g][ti]
                    ax_h_frac = TRACK_H / fig_h
                    ax_y_frac = (y_cursor - TRACK_H) / fig_h
                    ax = fig.add_axes([LMAR / fig_w, ax_y_frac,
                                       (fig_w - LMAR - RMAR) / fig_w, ax_h_frac])
                    ax.set_xlim(0, prot_len)
                    ax.set_ylim(0, 1)
                    ax.axis('off')
                    hits = 0
                    for res in sites:
                        c = _site_color(res, pep_df)
                        ax.plot(res, 0.5, '|', color=c, ms=3.5, mew=0.8, zorder=2)
                        if c != COL_NS:
                            hits += 1
                    # track label (left) and hits/total (right) — first tag only
                    if ti == 0:
                        ax.text(-0.02, 0.5, trk_name, transform=ax.transAxes,
                                ha='right', va='center', fontsize=4)
                    ax.text(1.01, 0.5, f'{hits}/{len(sites)}',
                            transform=ax.transAxes,
                            ha='left', va='center', fontsize=4,
                            color=colors[ti])
                    n_hit.append(hits)
                    y_cursor -= TRACK_H
                counts_list.append({'gene': g, 'track': trk_name,
                                    'n_site_residues': len(sites),
                                    **{f'hits_{labels[ti]}': n_hit[ti] for ti in range(n_tags)}})

            # ── domain bar ─────────────────────────────────────────────────
            ax_h_frac = DOM_H / fig_h
            ax_y_frac = (y_cursor - DOM_H) / fig_h
            ax = fig.add_axes([LMAR / fig_w, ax_y_frac,
                               (fig_w - LMAR - RMAR) / fig_w, ax_h_frac])
            ax.set_xlim(0, prot_len)
            ax.set_ylim(0, 1)
            ax.axis('off')
            # backbone
            ax.barh(0.5, prot_len, height=0.15, left=0, color='#e0e0e0',
                    align='center', lw=0)
            for dom in DOM[g]:
                dlabel, ds, de, dc = dom[0], dom[1], dom[2], dom[3]
                ax.barh(0.5, de - ds, height=0.55, left=ds,
                        color=dc, align='center', lw=0)
                mid = (ds + de) / 2
                span_in = (de - ds) / prot_len * (fig_w - LMAR - RMAR)
                txt_w_in = len(dlabel) * 0.035
                if span_in < txt_w_in + 0.04:
                    small_domains.append((g, dlabel, de - ds))
                else:
                    ax.text(mid, 0.5, dlabel, ha='center', va='center',
                            fontsize=4, color='k')
            # residue axis
            ax.set_xlim(0, prot_len)
            ax2 = ax.twiny()
            ax2.set_xlim(0, prot_len)
            tick_step = 20 if prot_len < 120 else 50
            ticks = list(range(0, prot_len + 1, tick_step))
            ax2.set_xticks(ticks)
            ax2.set_xticklabels([str(t) for t in ticks], fontsize=4)
            ax2.tick_params(axis='x', direction='out', length=2, width=0.75,
                            top=False, bottom=True, labelbottom=True, labeltop=False)
            ax2.spines['top'].set_visible(False)
            ax2.spines['right'].set_visible(False)
            ax2.spines['left'].set_visible(False)
            ax2.spines['bottom'].set_visible(True)
            ax2.spines['bottom'].set_linewidth(0.75)
            ax.text(0.5, -0.6, xlab, transform=ax.transAxes,
                    ha='center', va='top', fontsize=4.5, style='italic')
            y_cursor -= DOM_H + AXIS_H

    # note
    fig.text(LMAR / fig_w, BOT_PAD / fig_h * 0.8, note,
             ha='left', va='bottom', fontsize=3.5, color='#666666',
             wrap=True, transform=fig.transFigure,
             multialignment='left')

    # legend
    leg_items = [
        mpatches.Patch(color=COL_PROT, label='less PK-accessible (protected)'),
        mpatches.Patch(color=COL_EXP,  label='more PK-accessible (exposed)'),
        mpatches.Patch(color=COL_NS,   label='not significant / not detected'),
    ]
    fig.legend(handles=leg_items, loc='lower left',
               bbox_to_anchor=(LMAR / fig_w, 0.01),
               fontsize=4, frameon=False, ncol=1)

    fig.savefig(fname + '.png', dpi=600, bbox_inches='tight')
    fig.savefig(fname + '.svg', bbox_inches='tight')
    return fig, counts_list, (fig_w, fig_h), small_domains

# ── data ─────────────────────────────────────────────────────────────────────
PM  = pd.read_csv('shsp_peptides_myosin_ts.csv')
PMc = PM[~PM.peptide.str.contains(r'\*')]
SC  = pd.read_csv('HSP16_functional_sites_consensus.csv')
S_old = pd.read_csv('HSP16_functional_sites_from_SIP1_4YDZ.csv')

GENES = ['hsp-16.48']
TRKc = {}; DOM = {}; LEN = {}

for g in GENES:
    TRKc[g] = [(t, [int(r) for r in SC[(SC.gene == g) & (SC.track == t)].residue])
               for t in ['β4/β8 IXI pocket', 'β6+7 dimer interface', 'C-term IXI motif']]
    s = S_old[S_old.gene == g]
    reg = {r.track.split(' ', 1)[1]: tuple(int(x) for x in r.residue.split('-'))
           for r in s[s.track.str.startswith('region')].itertuples()}
    DOM[g] = [('NTR', *reg['NTR'], '#d9d9d9'),
              ('ACD', *reg['ACD'], '#8c8c8c'),
              ('CTR', *reg['CTR'], '#d9d9d9')]
    LEN[g] = reg['CTR'][1]

TAGS = [('ts15_vs_wt15', 'myo-ts/WT 15 °C'), ('ts25_vs_wt25', 'myo-ts/WT 25 °C')]

def groups(p):
    p = p.sort_values('start').reset_index(drop=True)
    used = np.zeros(len(p), bool); out = []
    for i in range(len(p)):
        if used[i]: continue
        grp = [i]; used[i] = True; e = p.end[i]; ch = True
        while ch:
            ch = False
            for j in range(len(p)):
                if not used[j] and p.start[j] <= e:
                    grp.append(j); used[j] = True; e = max(e, p.end[j]); ch = True
        out.append(p.loc[grp])
    return out

def collapse(p, drop_conflict=False):
    keep = []
    for g in groups(p):
        if (g.value > 0).any() and (g.value < 0).any():
            if drop_conflict: continue
            g = g[g.value > 0]
        keep.append(g.loc[g.value.abs().idxmax()])
    return pd.DataFrame(keep) if keep else pd.DataFrame(columns=['start', 'end', 'value'])

P = {}
for g in GENES:
    P[g] = []
    for tag, _ in TAGS:
        q = PMc[(PMc.gene == g) & PMc[f'sig_{tag}'].astype(bool)]
        p = pd.DataFrame({'start': q.start.values,
                          'end':   q.end.values,
                          'value': q[f'prot_{tag}'].astype(float).values})
        P[g].append(collapse(p, drop_conflict=True))

GRID = [(0, '', None, ['hsp-16.48'])]
note = ("myosin-ts dataset: unc-54(ts) vs WT at the same temperature. TO-corrected PK, limma; significant = adj p <= 0.05 and |log2| >= 1. "
        "Site tracks = cross-organism consensus from 25 sHSP structures (TM-align onto SIP-1 4YDZ, BLOSUM62 transfer to HSP-16): IXI pocket = ACD residues "
        "within 4 A of a docked C-terminal IXI in >= 50 % of structures (n = 14); dimer interface = ACD residues within 4 A of the dimer partner in >= 50 % "
        "of metazoan (beta7-interface) structures (n = 8); IXI motif = positions -5 to +4 around the central residue of I-P-I (135-137) contacting "
        "a neighbouring ACD in >= 50 % of metazoan structures. ACD = beta2-beta9. Overlapping peptides drawn once (largest |log2|); regions where overlapping peptides disagree in direction are removed entirely.")

fn = 'Fig_HSP16-48_myosinTS_2strip_noConflict'
fig, counts, size, small = pair_grid(
    GRID, P, TRKc, DOM, LEN,
    fname=fn,
    title='HSP-16.48: LiP-MS site tracks in myosin-ts',
    labels=[l for _, l in TAGS],
    colors=['#d95f0e', '#c994c7'],
    xlab='HSP-16.48 residue',
    note=note,
    gene_names={g: g for g in GENES},
)
pd.DataFrame(counts).to_csv(fn.replace('Fig_', 'counts_') + '.csv', index=False)
plt.close(fig)