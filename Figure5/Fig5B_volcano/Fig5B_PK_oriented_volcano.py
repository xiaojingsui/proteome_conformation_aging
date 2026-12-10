"""
Figure 5B (top) - peptide-level PK-accessibility volcanoes, myosin-ts vs WT at 15 C and 25 C,
re-oriented so the x-axis reads directly as MORE / LESS PK accessible in myosin-ts.

Orientation (manuscript Methods, LiP-MS section): for fully tryptic peptides a negative log2FC means
increased PK accessibility; for semi-tryptic (half) peptides a positive log2FC means increased PK
accessibility. Plotted x = log2FC (half) or -log2FC (full), so x > 0 = more PK accessible in myosin-ts.
log2FC is the TO-corrected limma value `corrected_avg_log2_fc_comparedby_wt_T_pk_ts_T`
(PK corrected by TO where the protein-level TO adj p <= 0.05).

Everything else follows the source notebooks
  source_notebooks/20250627_myosin_ts_volcano_15C_PK_total_Soluble_Change_TO_direction.ipynb   (cell 26-27)
  source_notebooks/20250627_myosin_ts_25C_volcano_PK_total_TO_change_TO_direction.ipynb        (cell 26-27)
  * significance: adj p <= 0.05 and |log2FC| >= 1, full + half peptides (|x| is unchanged by the flip)
  * 15 C only: UNC-54 peptides at >= 1.7-fold drawn in crimson (as in the original)
  * colours: myosin crimson, UNC-45 navy, sarcomere goldenrod, chaperones lightskyblue, other sig silver
  * green asterisks: the two G387R trypsin-artifact peptides (K.ASNMYGIGCEEFLK.A 382-395, G.IGCEEFLK.A 388-395)

Input: Fig5B_PK_oriented_plotdata.csv.gz (built by build_plotdata(); pass --rebuild to regenerate it from
the notebook pipeline - needs the feb_4_22 data folder).
Bottom block: total protein abundance (WCL, protein level, notebook cells 28-29), FDR <= 0.05 and >= 2-fold;
HSP-90, both HSP-70s and myosin always drawn in colour as in the original. Data: Fig5B_abundance_plotdata.csv.
Outputs: Fig5B_PK_oriented.svg (editable text, grey background dots rasterised at 600 dpi), .pdf, .png
"""
import sys, re, io, contextlib
import numpy as np, pandas as pd, matplotlib as mpl, matplotlib.pyplot as plt
from matplotlib.lines import Line2D

NB = ('/Users/xiaojingsui/Library/CloudStorage/OneDrive-NorthwesternUniversity/Python scripts/manuscript/'
      'Fig 1/20250627_myosin_ts_volcano_15C_PK_total_Soluble_Change_TO_direction.ipynb')
G387R = {'K.ASNMYGIGCEEFLK.A', 'G.IGCEEFLK.A'}

def run_pipeline():
    """Re-run notebook cells 0-25 (export cells 4/8/17 skipped; pandas>=2 regex fix); return df_annotate."""
    import json
    cells = [''.join(c['source']) for c in json.load(open(NB))['cells'] if c['cell_type'] == 'code']
    g = {'display': lambda *a, **k: None}
    for k in range(26):
        if k in (4, 8, 17):          # these write CSVs into the limma folder - not needed
            continue
        code = cells[k].replace('/Users/xiaojingsui/OneDrive - Northwestern University/',
                                '/Users/xiaojingsui/Library/CloudStorage/OneDrive-NorthwesternUniversity/')
        if k == 1:
            code = code.replace("df.columns.str.replace(replace_str,'')", "df.columns.str.replace(replace_str,'',regex=True)")
        with contextlib.redirect_stdout(io.StringIO()):
            exec('\n'.join(l for l in code.split('\n') if not l.strip().startswith('%')), g)
    return g['df_annotate']

def build_plotdata(out='Fig5B_PK_oriented_plotdata.csv.gz', out_wcl='Fig5B_abundance_plotdata.csv'):
    """Write the peptide (PK) and protein (WCL) plot tables used by main()."""
    D = run_pipeline()
    rows = []
    for T in ('15', '25'):
        x, p = f'corrected_avg_log2_fc_comparedby_wt_{T}_pk_ts_{T}', f'adj_p-val_comparedby_wt_{T}_pk_ts_{T}'
        base = (D[p] <= 0.05) & (D['pk peptides'] > 0) & D['peptidetype'].isin(['full', 'half'])
        sig = set(D.loc[base & (D[x].abs() >= 1), 'peptidesequence'])
        myo = set(D.loc[base & (D[x].abs() >= np.log2(1.7)) & (D['genesymbol_clean'] == 'unc-54'), 'peptidesequence'])
        d = D[D['peptidetype'].isin(['full', 'half']) & D[x].notna() & D[p].notna()].drop_duplicates('peptidesequence')
        t = d[['peptidesequence', 'proteinid', 'genesymbol_clean', 'annotate_13', 'peptidetype', 'startposition', 'endposition']].copy()
        t.insert(0, 'temperature_C', int(T))
        t['raw_log2fc_ts_vs_wt'] = d[x]
        t['pk_accessibility_log2'] = np.where(d['peptidetype'] == 'full', -d[x], d[x])
        t['adj_p'] = d[p]; t['neg_log10_fdr'] = -np.log10(d[p])
        t['significant'] = d['peptidesequence'].isin(sig)
        t['myosin_1p7fold_overlay'] = d['peptidesequence'].isin(myo) if T == '15' else False
        t['G387R_artifact'] = d['peptidesequence'].isin(G387R)
        rows.append(t)
    pd.concat(rows, ignore_index=True).to_csv(out, index=False, compression='gzip')
    prow = []
    for T in ('15', '25'):                       # total protein abundance (WCL, not corrected), notebook cells 28-29
        x, p = f'corrected_avg_log2_fc_comparedby_wt_{T}_wcl_ts_{T}', f'adj_p-val_comparedby_wt_{T}_wcl_ts_{T}'
        sig = set(D.loc[(D[p] <= 0.05) & (D['wcl peptides'] > 0) & (D[x].abs() >= 1), 'proteinid'])
        d = D[D[x].notna() & D[p].notna()].drop_duplicates('proteinid')
        t = d[['proteinid', 'genesymbol_clean', 'annotate_13']].copy(); t.insert(0, 'temperature_C', int(T))
        t['log2fc_ts_vs_wt'] = d[x]; t['adj_p'] = d[p]; t['neg_log10_fdr'] = -np.log10(d[p])
        t['significant'] = d['proteinid'].isin(sig)
        prow.append(t)
    pd.concat(prow, ignore_index=True).to_csv(out_wcl, index=False)

# ---------------------------------------------------------------- style (Fig 5 / Fig 1B house style)
TXT, INK, GREEN = '#231F20', '#030405', '#39B54A'
STYLE = ({
    'svg.fonttype': 'none', 'pdf.fonttype': 42, 'font.family': 'Arial', 'font.size': 7,
    'mathtext.fontset': 'custom', 'mathtext.rm': 'Arial', 'mathtext.it': 'Arial:italic', 'mathtext.bf': 'Arial:bold',
    'axes.labelsize': 7, 'xtick.labelsize': 7, 'ytick.labelsize': 7, 'text.color': TXT, 'axes.labelcolor': TXT,
    'xtick.color': 'black', 'ytick.color': 'black', 'axes.edgecolor': 'black', 'axes.linewidth': 0.5,
    'xtick.major.size': 2, 'ytick.major.size': 2, 'xtick.major.width': 0.75, 'ytick.major.width': 0.75,
    'xtick.major.pad': 1.5, 'ytick.major.pad': 1.5, 'xtick.direction': 'out', 'ytick.direction': 'out',
    'axes.spines.top': False, 'axes.spines.right': False, 'axes.grid': False,
    'axes.facecolor': 'none', 'figure.facecolor': 'white', 'savefig.transparent': False})
# applied inside main(), after any --rebuild (notebook cell 0 calls sns.set(), which resets rcParams)
CAT = [('1chaperone', 'lightskyblue', 'chaperones'), ('2sarcomere', 'goldenrod', 'sarcomere'),
       ('4unc-45', 'navy', 'UNC-45'), ('3myosin (unc-54)', 'crimson', 'myosin (UNC-54)')]
TCOL = {15: '#87788F', 25: '#855BA5'}
FW, AW, AH = 4.34, 1.82, 1.33
AX0 = {15: 0.36, 25: 0.36 + AW + 0.14}
# vertical layout (inches from bottom): abundance block, legend row, conformation block
Y_WCL, Y_LEG, Y_PK = 0.66, 2.36, 3.20
FH = Y_PK + AH + 0.38

# ---- conformation (PK) labels: leaders run to every significant peptide of that gene
LAB_PK = {15: {'hsp-16.48': (-5.8, 7.0, 'left', TXT), 'hsp-16.2': (0.0, 13.3, 'center', TXT)},
          25: {'hsp-16.48': (-5.8, 15.6, 'left', TXT), 'hsp-16.2': (-5.8, 14.0, 'left', TXT),
               'far-2': (-5.8, 3.4, 'left', '#58595B')}}
AST = {(15, 'K.ASNMYGIGCEEFLK.A'): (-0.17, 'right'), (15, 'G.IGCEEFLK.A'): (-0.17, 'right'),
       (25, 'K.ASNMYGIGCEEFLK.A'): (0.17, 'left'), (25, 'G.IGCEEFLK.A'): (-0.17, 'right')}
# ---- abundance (WCL) labels: one protein each, same set as the published panel
NAME = {'hsp-16.41': 'HSP-16.41', 'hsp-16.1': 'HSP-16.1', 'hsp-16.2': 'HSP-16.2', 'hsp-16.48': 'HSP-16.48',
        'hsp-70': 'HSP-70 (C12C8.1)', 'F44E5.4': 'HSP-70 (F44E5.4)', 'unc-45': 'UNC-45', 'daf-21': 'HSP-90',
        'hsp-12.3': 'HSP-12.3', 'unc-54': 'myosin (UNC-54)'}
LAB_WCL = {15: {'hsp-16.41': (6.7, 18.4, 'right'), 'hsp-16.1': (4.2, 15.2, 'left'), 'hsp-16.48': (5.0, 13.8, 'left'),
                'hsp-16.2': (5.0, 10.4, 'left'), 'unc-45': (-1.3, 17.6, 'right'), 'hsp-70': (-1.4, 11.6, 'right'),
                'F44E5.4': (1.9, 8.4, 'left'), 'daf-21': (1.9, 4.6, 'left'), 'hsp-12.3': (-4.0, 3.6, 'right'),
                'unc-54': (-1.4, 7.6, 'right')},
           25: {'hsp-70': (2.9, 21.3, 'left'), 'F44E5.4': (2.7, 18.6, 'left'), 'unc-45': (-1.3, 20.8, 'right'),
                'unc-54': (-2.1, 18.9, 'right'), 'hsp-16.1': (5.3, 15.2, 'left'), 'hsp-16.41': (5.3, 13.8, 'left'),
                'hsp-16.48': (5.3, 12.4, 'left'), 'hsp-16.2': (5.3, 11.0, 'left'), 'hsp-12.3': (-3.0, 5.6, 'right'),
                'daf-21': (-6.6, 3.0, 'left')}}
# proteins drawn in colour regardless of significance (notebook cell 28: HSP-90, both HSP-70s, myosin)
FORCE = {'daf-21': 'lightskyblue', 'hsp-70': 'lightskyblue', 'F44E5.4': 'lightskyblue', 'unc-54': 'crimson'}

def anchor(x0, y0, x1, y1, px, py, padx=0.08, pady=0.25):
    if px > x1:   return (x1 + padx, (y0 + y1) / 2)
    if px < x0:   return (x0 - padx, (y0 + y1) / 2)
    return ((x0 + x1) / 2, y0 - pady if py < y0 else y1 + pady)

def draw_label(fig, ax, text, lx, ly, ha, col, targets, min_len_in=0.05):
    r = fig.canvas.get_renderer(); inv = ax.transData.inverted()
    t = ax.text(lx, ly, text, fontsize=6, ha=ha, va='center', color=col, zorder=7)
    (x0, y0), (x1, y1) = inv.transform(t.get_window_extent(r).get_points())
    for px, py in targets:
        a = anchor(x0, y0, x1, y1, px, py)
        d_in = np.hypot(*(ax.transData.transform(a) - ax.transData.transform((px, py)))) / fig.dpi
        if d_in >= min_len_in:
            ax.plot([a[0], px], [a[1], py], color='#808080', lw=0.4, zorder=5.5, solid_capstyle='round')

def frame(fig, ax, T, xmax, ymax, yticks, show_y, block_y, arrow_words):
    for xv in (-1, 1): ax.axvline(xv, color='grey', ls='--', lw=0.75, zorder=5)   # guides in front of points
    ax.axhline(-np.log10(0.05), color='grey', ls='--', lw=0.75, zorder=5)
    ax.text(xmax - 0.1, -np.log10(0.05) + 0.02 * ymax, 'FDR = 0.05', fontsize=6, ha='right', va='bottom', color='#221F20', zorder=7)
    ax.set_xlim(-xmax, xmax); ax.set_ylim(0, ymax)
    ax.set_xticks(np.arange(-xmax, xmax + 1, 2)); ax.set_yticks(yticks)
    ax.set_xticklabels([str(v).replace('-', '\u2212') for v in range(-xmax, xmax + 1, 2)])
    if show_y: ax.set_ylabel('\u2212Log$_{10}$ (FDR)', labelpad=2)
    else: ax.set_yticklabels([])
    ax.set_xlabel('Log$_2$ ($\\it{myosin}$-$\\it{ts}$/WT)', labelpad=2)
    top = (block_y + AH) / FH + 0.006
    fig.text(AX0[T] / FW + 0.005, top, 'WT', fontsize=7, fontweight='bold', color=INK, ha='left', va='bottom')
    fig.text((AX0[T] + AW / 2) / FW, top, f'{T}°C', fontsize=7, fontweight='bold', color=TCOL[T], ha='center', va='bottom')
    fig.text((AX0[T] + AW) / FW, top, 'myosin-ts', fontsize=7, fontweight='bold', fontstyle='italic', color=INK, ha='right', va='bottom')
    ya = -0.275                                   # direction arrows below the x label
    kw = dict(arrowstyle='-|>,head_length=0.35,head_width=0.18', lw=0.6, color=TXT, shrinkA=0, shrinkB=0)
    ax.annotate('', xy=(0.0, ya), xytext=(0.40, ya), xycoords='axes fraction', arrowprops=kw, annotation_clip=False)
    ax.annotate('', xy=(1.0, ya), xytext=(0.60, ya), xycoords='axes fraction', arrowprops=kw, annotation_clip=False)
    for xf, word in [(0.20, arrow_words[0]), (0.80, arrow_words[1])]:
        ax.text(xf, ya - 0.03, word, transform=ax.transAxes, fontsize=6, ha='center', va='top')
        ax.text(xf, ya - 0.105, 'in $\\it{myosin}$-$\\it{ts}$', transform=ax.transAxes, fontsize=6, ha='center', va='top')

def panel_pk(fig, d, T, show_y):
    ax = fig.add_axes([AX0[T] / FW, Y_PK / FH, AW / FW, AH / FH])
    ns, so = d[~d.significant], d[d.significant & (d.annotate_13 == 'other')]
    ax.scatter(ns.acc, ns.y, s=5, c='gainsboro', edgecolors='none', zorder=1, rasterized=True)
    ax.scatter(so.acc, so.y, s=7, c='silver', edgecolors='white', linewidths=0.2, zorder=2, rasterized=True)
    for key, col, _ in CAT:
        c = d[d.significant & (d.annotate_13 == key)]
        ax.scatter(c.acc, c.y, s=10, c=col, edgecolors='white', linewidths=0.25, zorder=4)
    mo = d[d.myosin_1p7fold_overlay]
    ax.scatter(mo.acc, mo.y, s=10, c='crimson', edgecolors='white', linewidths=0.25, zorder=4.5)
    for _, p in d[d.G387R_artifact].iterrows():
        dx, ha = AST[(T, p.peptidesequence)]
        ax.text(p.acc + dx, p.y - 0.35, '*', color=GREEN, fontsize=9, fontweight='bold', ha=ha, va='center', zorder=6)
    frame(fig, ax, T, 6, 17, [0, 5, 10, 15], show_y, Y_PK, ('Less PK accessible', 'More PK accessible'))
    for gene, (lx, ly, ha, col) in LAB_PK[T].items():
        pts = d[d.significant & (d.genesymbol_clean == gene)]
        draw_label(fig, ax, gene.upper(), lx, ly, ha, col, list(zip(pts.acc, pts.y)), min_len_in=0)
    return ax

def panel_wcl(fig, d, T, show_y):
    ax = fig.add_axes([AX0[T] / FW, Y_WCL / FH, AW / FW, AH / FH])
    forced = d.genesymbol_clean.isin(FORCE)
    ns, so = d[~d.significant & ~forced], d[d.significant & (d.annotate_13 == 'other') & ~forced]
    ax.scatter(ns.x, ns.y, s=5, c='gainsboro', edgecolors='none', zorder=1, rasterized=True)
    ax.scatter(so.x, so.y, s=7, c='silver', edgecolors='white', linewidths=0.2, zorder=2, rasterized=True)
    for key, col, _ in CAT:
        c = d[d.significant & (d.annotate_13 == key) & ~forced]
        ax.scatter(c.x, c.y, s=10, c=col, edgecolors='white', linewidths=0.25, zorder=4)
    for gene, col in FORCE.items():
        c = d[d.genesymbol_clean == gene]
        ax.scatter(c.x, c.y, s=10, c=col, edgecolors='white', linewidths=0.25, zorder=4.5)
    frame(fig, ax, T, 8, 22, [0, 5, 10, 15, 20], show_y, Y_WCL, ('Down', 'Up'))
    for gene, (lx, ly, ha) in LAB_WCL[T].items():
        c = d[d.genesymbol_clean == gene]
        draw_label(fig, ax, NAME[gene], lx, ly, ha, TXT, list(zip(c.x, c.y)))
    return ax

def main(data='Fig5B_PK_oriented_plotdata.csv.gz', data_wcl='Fig5B_abundance_plotdata.csv', stem='Fig5B_PK_oriented'):
    mpl.rcdefaults(); mpl.rcParams.update(STYLE)
    pk = pd.read_csv(data).rename(columns={'pk_accessibility_log2': 'acc', 'neg_log10_fdr': 'y'})
    wcl = pd.read_csv(data_wcl).rename(columns={'log2fc_ts_vs_wt': 'x', 'neg_log10_fdr': 'y'})
    fig = plt.figure(figsize=(FW, FH))
    for T, show_y in [(15, True), (25, False)]:
        panel_pk(fig, pk[pk.temperature_C == T], T, show_y)
        panel_wcl(fig, wcl[wcl.temperature_C == T], T, show_y)
    cx = (AX0[15] + (AX0[25] + AW - AX0[15]) / 2) / FW
    fig.text(cx, (FH - 0.03) / FH, 'Protein conformation (Peptides)', fontsize=8, fontweight='bold', color='#29ABE2', ha='center', va='top')
    fig.text(cx, (Y_WCL + AH + 0.31) / FH, 'Total protein abundance (Proteins)', fontsize=8, fontweight='bold', color='#221F20', ha='center', va='top')
    hs = [Line2D([], [], ls='none', marker='o', ms=3.6, mfc=c, mec='white', mew=0.25) for _, c, _ in CAT[::-1]]
    fig.legend(hs, [n for *_, n in CAT[::-1]], loc='lower center', bbox_to_anchor=(cx, Y_LEG / FH),
               ncol=4, frameon=False, fontsize=7, handletextpad=0.1, columnspacing=1.0, borderaxespad=0.1)
    fig.savefig(stem + '.svg', dpi=600); fig.savefig(stem + '.pdf', dpi=600); fig.savefig(stem + '.png', dpi=300)
    return fig

if __name__ == '__main__':
    if '--rebuild' in sys.argv:
        build_plotdata()
    main()
