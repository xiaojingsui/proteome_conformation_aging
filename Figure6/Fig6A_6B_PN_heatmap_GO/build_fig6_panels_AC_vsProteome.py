"""Fig 6A (PN conformation heatmap) and the enrichment panel drawn to its right (Fig 6B when FIG6B_MODE=go, the default).
The enrichment panel is called "panel C" in this docstring, in variable names and in output file names.

A  PN protein-conformation heatmap (PN proteins x 7 conditions), rows grouped by stress-specificity cluster.
   Cluster brackets carry end ticks pointing outward (toward the labels); drawn by heatmap_into() in
   build_fig6_heatmaps.py (same folder).
C  PN group over-representation for the PN members of each cluster, tested against the whole quantified
   proteome (proteins quantified in all three datasets) rather than against the quantified PN.
   One-sided Fisher's exact test, BH-FDR within each cluster and annotation level; shown: FDR < 0.05 and
   >= 3 proteins. Placed directly right of the heatmap. Rows in blocks: translation, chaperone (chaperones, then
   folding enzymes), proteasome, autophagy-lysosome, other; HIDE_GROUPS are significant but not drawn (marked in
   the CSV). The small square left of each row is the group's PN branch colour (majority branch of its quantified
   members; same key as the PN strip of A).

Inputs : build_fig6_data.py + build_fig6_heatmaps.py (this folder) -> peptide tables + working PN list
Outputs: <OUT>/Fig6_panelsAC_PNvsProteome.{png,svg,pdf}
         <OUT>/Fig6C_PNgroup_vs_proteome_plotted_dots.csv   (every dot in panel C)
         <OUT>/Fig6C_PN_enrichment_vs_proteome_all_levels.csv (branch / class / group, all tests)
Usage  : python build_fig6_panels_AC_vsProteome.py [OUT_DIR]
"""
import os, sys
import numpy as np, pandas as pd, matplotlib as mpl
if __name__ == '__main__':
    mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Rectangle
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests

SRC = globals().get('SRC_DIR') or os.path.dirname(os.path.abspath(__file__))
OUT = globals().get('OUT_DIR') or (sys.argv[1] if __name__ == '__main__' and len(sys.argv) > 1 else os.getcwd())
os.makedirs(OUT, exist_ok=True)

# ---------------- panel C parameters ----------------
LEVEL = 'pn_group'            # 'pn_branch' | 'pn_class' | 'pn_group'
MODE = os.environ.get('FIG6B_MODE', 'go')   # 'pn_group' (PN-category test, in-script) | 'go' (PANTHER GO, from fetch_fig6B_go_panther.py)
# GO mode: curated, non-redundant GO terms (full GO, PANTHER over-representation, FDR < FDR_MAX, n >= N_MIN),
# rows in blocks: translation, folding / stress response, degradation, other. One term per concept; parents/children of a chosen
# term are left out (e.g. 'ribosome', 'ribosomal subunit' -> 'cytosolic ribosome'; 'proteasome complex' -> 'proteasome core complex').
GO_TERMS = [  # (go_id, display label, ontology)
    ('GO:0022626', 'Cytosolic ribosome', 'CC'), ('GO:0005761', 'Mitochondrial ribosome', 'CC'),
    ('GO:0002181', 'Cytoplasmic translation', 'BP'), ('GO:0006413', 'Translational initiation', 'BP'),
    ('GO:0042254', 'Ribosome biogenesis', 'BP'),
    ('GO:0006457', 'Protein folding', 'BP'),
    ('GO:0005839', 'Proteasome core complex', 'CC'), ('GO:0010498', 'Proteasomal protein catabolic process', 'BP'),
    ('GO:0016567', 'Protein ubiquitination', 'BP')]
ONTO_COLOR = {'CC': '#4d4d4d', 'BP': '#a6a6a6', 'MF': '#d9d9d9'}
# PN branch of each GO row (square colour, same key as the PN strip of A); mitoribosomal proteins sit in the Translation
# branch of the PN list, so 'Mitochondrial ribosome' is coloured Translation, not Mitochondrial proteostasis
GO_BRANCH = {'GO:0022626': 'Translation', 'GO:0005761': 'Translation', 'GO:0002181': 'Translation', 'GO:0006413': 'Translation',
             'GO:0042254': 'Translation', 'GO:0006457': 'Cytonuclear proteostasis', 'GO:0005839': 'Ubiquitin Proteasome System',
             'GO:0010498': 'Ubiquitin Proteasome System', 'GO:0016567': 'Ubiquitin Proteasome System'}
FDR_MAX, N_MIN = 0.05, 3      # display filter (n >= 3: with a PN-only foreground, 1-of-2 groups pass FDR on membership alone)
FMAX = 6                      # colour cap for -log10 FDR
SHOW_BRANCH_MARKERS = True
RENAME = {'core particle subunit': 'Proteasome core particle', 'regulatory particle subunit': 'Proteasome regulatory particle',
          'ULK1 pathway, direct': 'ULK1 pathway', 'Class 3 PI3K complex 1, direct': 'Class 3 PI3K complex 1'}
# rows: significant but not displayed (kept in the CSV with shown_in_panel = False)
HIDE_GROUPS = {'Lysosomal carbohydrate catabolism', 'Lysosomal lipid catabolism', 'Nuclear pore complex', 'Histone chaperone',
               'Retrograde transport'}
MOVE_TO_BOTTOM = ['Protein disulfide isomerases']   # rows drawn last, in this order
# groups exempt from the n >= N_MIN display filter (FDR < FDR_MAX still required):
# HSP90 system is significant in 'all three' with n = 2 (daf-21, ruvb-2) and is shown as an exception
N_MIN_EXCEPTIONS = {'HSP90 system'}
PLACE_AFTER = {'HSP90 system': 'HSP70 system'}        # row placement override: draw directly below the named row
ROW_H = 0.14                                          # panel-C row pitch (inches)
# row blocks, top to bottom; within a block: chaperones before folding enzymes, then min FDR
THEME_ORDER = ['translation', 'chaperone', 'proteasome', 'autophagy', 'other']
def theme_of(branch, pn_class):
    if branch == 'Translation': return 'translation'
    if pn_class in ('Chaperone', 'Folding enzyme'): return 'chaperone'
    if pn_class == 'Proteasome and associated proteins': return 'proteasome'
    if branch == 'Autophagy-Lysosome Pathway': return 'autophagy'
    return 'other'

# ---------------- style helpers ----------------
def apply_figure_style(*, frame="open", font=None, sizes=(8, 7, 6), grid=False):
    base, secondary, tick = sizes
    boxed = (frame == "boxed")
    rc = {"font.family": "sans-serif", "font.size": base, "axes.labelsize": base, "axes.titlesize": base,
          "legend.fontsize": secondary, "xtick.labelsize": tick, "ytick.labelsize": tick, "axes.linewidth": 0.6,
          "xtick.direction": "out", "ytick.direction": "out", "xtick.major.size": 3, "ytick.major.size": 3,
          "xtick.major.width": 0.6, "ytick.major.width": 0.6, "axes.spines.top": boxed, "axes.spines.right": boxed,
          "axes.spines.left": frame != "none", "axes.spines.bottom": frame != "none", "axes.grid": bool(grid),
          "legend.frameon": False, "figure.dpi": 200, "savefig.dpi": 300, "savefig.bbox": "tight",
          "axes.titleweight": "normal", "axes.titlelocation": "left", "axes.labelweight": "normal",
          "lines.linewidth": 1.2, "patch.linewidth": 0.6, "pdf.fonttype": 42, "ps.fonttype": 42}
    if font:
        rc["font.sans-serif"] = [font, "DejaVu Sans"]
    mpl.rcParams.update(rc)

PHYSCHEM_PALETTE = {"annotation_pk_day6": "lightblue", "annotation_pk_day9": "#4682b4", "annotation_pk_q35": "#90ee90",
                    "annotation_pk_q40": "#228B22", "annotation_pk_myo_ts_15": "#cdb4db", "annotation_pk_myo_ts_25": "#9d4edd"}

# ---------------- data layer + heatmap conventions ----------------
exec(open(os.path.join(SRC, 'build_fig6_data.py')).read())       # load_peptides, build_protein_table, annotate, D
exec(open(os.path.join(SRC, 'build_fig6_heatmaps.py')).read())   # heatmap_into, arrange, SPEC_*, BRANCH_*, HEAT_CMAP

common = load_peptides()
prot, pep = build_protein_table(common)
prot = annotate(prot)                                            # 'branch' from the working PN list
pn_first = pd.read_csv(D / 'summary/celegans_pn/working_ver_with_symbols.csv').drop_duplicates('symbol_ncbi').set_index('symbol_ncbi')
for c in ['class', 'group']:
    prot['pn_' + c] = prot['genesymbol_clean'].map(pn_first[c])
prot['pn_branch'] = prot['branch']
prot['spec'] = prot.apply(spec_class, axis=1)

# background: every protein quantified in all three datasets (same gene-symbol mapping as `prot`)
gm = pd.read_csv(D / 'summary/comparison/unc15_polyQ_hs_pk_proteinid_genename_chaperome.csv', usecols=['proteinid', 'genesymbol_clean'],
                 low_memory=False).drop_duplicates('proteinid').set_index('proteinid')
bg = pd.DataFrame(index=sorted(common['proteinid_common'].unique()))
bg['genesymbol_clean'] = bg.index.map(gm['genesymbol_clean'])
bg['genesymbol_clean'] = bg['genesymbol_clean'].fillna(
    bg.index.to_series().str.split('|').str[2].str.replace('_CAEEL', '', regex=False).str.lower())
for c in ['branch', 'class', 'group']:
    bg['pn_' + c] = bg['genesymbol_clean'].map(pn_first[c])
bg['pn_branch'] = bg['pn_branch'].fillna('non-pn')
assert set(prot.index) <= set(bg.index)
assert (bg.loc[prot.index, 'pn_branch'].values == prot['branch'].values).all()

# ---------------- panel C statistics: PN members of each cluster vs the whole proteome ----------------
def enrich_vs_bg(ids, level, bgx):
    """one-sided Fisher over-representation of each PN category among `ids` vs background `bgx`;
    BH-FDR across the categories with >= 1 hit"""
    inb = bgx.index.isin(ids); rows = []
    for cat in bgx[level].dropna().unique():
        if cat == 'non-pn': continue
        isc = (bgx[level] == cat).values
        a, b_, c, d_ = (inb & isc).sum(), (inb & ~isc).sum(), (~inb & isc).sum(), (~inb & ~isc).sum()
        if a == 0: continue
        o, p = fisher_exact([[a, b_], [c, d_]], alternative='greater')
        rows.append(dict(category=cat, n_in_cluster=int(a), cluster_PN_size=int(inb.sum()), n_in_proteome=int(a + c),
                         proteome_size=len(bgx), fold_vs_proteome=(a / inb.sum()) / ((a + c) / len(bgx)), odds_ratio=o, p=p,
                         members=', '.join(sorted(bgx.loc[inb & isc, 'genesymbol_clean']))))
    r = pd.DataFrame(rows)
    r['fdr'] = multipletests(r['p'], method='fdr_bh')[1]
    return r

pnp = prot[prot['branch'] != 'non-pn']
res = []
for s in SPEC_ORDER:
    ids = pnp.index[pnp['spec'] == s]
    for lvl in ['pn_branch', 'pn_class', 'pn_group']:
        r_ = enrich_vs_bg(ids, lvl, bg); r_.insert(0, 'level', lvl.replace('pn_', '')); r_.insert(0, 'cluster', s); res.append(r_)
enr = pd.concat(res, ignore_index=True)
enr.to_csv(os.path.join(OUT, 'Fig6C_PN_enrichment_vs_proteome_all_levels.csv'), index=False)

lvl_name = LEVEL.replace('pn_', '')
_pass_n = (enr['n_in_cluster'] >= N_MIN) | enr['category'].isin(N_MIN_EXCEPTIONS)
sel = enr[(enr['level'] == lvl_name) & (enr['fdr'] < FDR_MAX) & _pass_n].copy()
sel['n_min_exception'] = sel['n_in_cluster'] < N_MIN                # True = drawn only because of N_MIN_EXCEPTIONS
DAGGER = ''                                                         # exception mark on row label / title; '' = no mark
_lab = lambda t: RENAME.get(t, t) + (DAGGER if t in N_MIN_EXCEPTIONS else '')
sel['label'] = sel['category'].map(_lab)
# branch / class of each category = majority among its quantified members (branch sets the square colour)
pnbg = bg[bg['pn_branch'] != 'non-pn']
majority = lambda s: s.value_counts().index[0] if s.notna().any() else np.nan
maj_branch = pnbg.dropna(subset=[LEVEL]).groupby(LEVEL)['pn_branch'].agg(majority)
maj_class = pnbg.dropna(subset=[LEVEL]).groupby(LEVEL)['pn_class'].agg(majority)
sel['branch'] = sel['category'].map(maj_branch) if LEVEL != 'pn_branch' else sel['category']
sel['pn_class'] = sel['category'].map(maj_class) if LEVEL == 'pn_group' else (sel['category'] if LEVEL == 'pn_class' else np.nan)
sel['theme'] = [theme_of(b, c) for b, c in zip(sel['branch'], sel['pn_class'])]
sel['theme_rank'] = sel['theme'].map({t: i for i, t in enumerate(THEME_ORDER)})
sel['class_rank'] = (sel['pn_class'] != 'Chaperone').astype(int)
sel['shown_in_panel'] = ~(sel['category'].isin(HIDE_GROUPS) | sel['label'].isin(HIDE_GROUPS))
shown = sel[sel['shown_in_panel']]
rows_df = (shown.groupby('label').agg(theme_rank=('theme_rank', 'first'), class_rank=('class_rank', 'first'),
                                      branch=('branch', 'first'), min_fdr=('fdr', 'min'))
           .sort_values(['theme_rank', 'class_rank', 'min_fdr']))
_bottom = [RENAME.get(t, t) for t in MOVE_TO_BOTTOM if RENAME.get(t, t) in rows_df.index]
rows_df = rows_df.loc[[t for t in rows_df.index if t not in _bottom] + _bottom]
term_order = rows_df.index.tolist()
for _t, _after in PLACE_AFTER.items():                               # explicit placement overrides
    _t, _after = _lab(_t), _lab(_after)
    if _t in term_order and _after in term_order:
        term_order.remove(_t); term_order.insert(term_order.index(_after) + 1, _t)
rows_df = rows_df.loc[term_order]
sel['row'] = sel['label'].map({t: i + 1 for i, t in enumerate(term_order)})
sel = sel.sort_values(['shown_in_panel', 'row', 'cluster'], ascending=[False, True, True])
sel.drop(columns=['theme_rank', 'class_rank']).to_csv(os.path.join(OUT, f'Fig6C_PN{lvl_name}_vs_proteome_plotted_dots.csv'), index=False)
rows_df['marker_color'] = rows_df['branch'].map(BRANCH_COLOR)
PANEL_TITLE = f'PN group enrichment vs proteome (FDR < {FDR_MAX:g}, n \u2265 {N_MIN})'
DOTS_CSV = f'Fig6C_PN{lvl_name}_vs_proteome_plotted_dots.csv'
FIG_NAME = 'Fig6_panelsAC_PNvsProteome'
if MODE == 'go':
    go_path = os.path.join(OUT, 'Fig6B_GO_panther_PNmembers_vs_proteome.csv')
    assert os.path.exists(go_path), f'run fetch_fig6B_go_panther.py {OUT} first ({go_path} missing)'
    go = pd.read_csv(go_path)
    go = go[~go['slim'].astype(bool)]
    lab_of = {g: l for g, l, o in GO_TERMS}; onto_of = {g: o for g, l, o in GO_TERMS}
    gsel = go[go['go_id'].isin(lab_of) & (go['fdr'] < FDR_MAX) & (go['n_list'] >= N_MIN)].copy()
    sel = pd.DataFrame(dict(cluster=gsel['cluster'], go_id=gsel['go_id'], term=gsel['term'], onto=gsel['go_id'].map(onto_of),
                            label=gsel['go_id'].map(lab_of), n_in_cluster=gsel['n_list'].astype(int), cluster_PN_size=gsel['n_cluster'],
                            n_in_proteome=gsel['n_ref'].astype(int), fold_vs_proteome=gsel['fold'], p=gsel['p'], fdr=gsel['fdr']))
    sel['n_min_exception'] = False; sel['shown_in_panel'] = True
    shown = sel
    term_order = [l for g, l, o in GO_TERMS if l in set(shown['label'])]
    rows_df = pd.DataFrame(index=term_order)
    rows_df['branch'] = [GO_BRANCH[g] for g, l, o in GO_TERMS if l in term_order]
    rows_df['marker_color'] = rows_df['branch'].map(BRANCH_COLOR)
    sel['branch'] = sel['go_id'].map(GO_BRANCH)
    sel['row'] = sel['label'].map({t: i + 1 for i, t in enumerate(term_order)})
    sel = sel.sort_values(['row', 'cluster'])
    DOTS_CSV = 'Fig6B_GO_vs_proteome_plotted_dots.csv'
    sel.to_csv(os.path.join(OUT, DOTS_CSV), index=False)
    PANEL_TITLE = f'GO enrichment of PN members vs proteome (FDR < {FDR_MAX:g}, n \u2265 {N_MIN})'
    FIG_NAME = 'Fig6_panelsAB_PNvsProteome_GO'

# ---------------- figure ----------------
FW, FH = 9.0, 5.1                                                # canvas; saved with a tight bounding box
IN = lambda x, y, w, h: [x / FW, y / FH, w / FW, h / FH]
fig = plt.figure(figsize=(FW, FH))
HM_X, HM_Y, HM_W, HM_H = 1.22, 0.66, 2.05, 3.35                 # heatmap block (heat 80 %, PN strip 6 %)

# (A) heatmap with outward bracket ticks
df_pn = arrange(pnp)
ax_hm, ax_pnstrip = heatmap_into(fig, IN(HM_X, HM_Y, HM_W, HM_H), df_pn, 'PN protein conformation')
heat_w = 0.80 * HM_W
cax = fig.add_axes(IN(HM_X + heat_w / 2 - 0.40, HM_Y - 0.32, 0.80, 0.08))
cb = fig.colorbar(mpl.cm.ScalarMappable(cmap=HEAT_CMAP, norm=mpl.colors.Normalize(VMIN, VMAX)), cax=cax, orientation='horizontal')
cb.set_ticks([0, 1, 2, 3]); cb.outline.set_linewidth(0.5)
cax.tick_params(length=2, width=0.5, labelsize=7)
cax.set_title('|log2 FC (stress/WT)|', fontsize=7, pad=3, loc='center')

# PN branch key directly right of the heatmap's PN strip, top-aligned with the first heatmap row
strip_right = HM_X + 0.88 * HM_W
hb = [Patch(facecolor=BRANCH_COLOR[b], label=BRANCH_SHORT[b]) for b in BRANCH_ORDER]
leg_pn = fig.legend(handles=hb, loc='upper left', bbox_to_anchor=((strip_right + 0.18) / FW, (HM_Y + HM_H) / FH), ncol=1,
                    frameon=False, fontsize=7, handlelength=1.0, handleheight=1.0, labelspacing=0.3, borderaxespad=0,
                    handletextpad=0.5, title='PN branch', title_fontsize=7, alignment='left')
fig.canvas.draw(); rend = fig.canvas.get_renderer()
leg_right = leg_pn.get_window_extent(rend).x1 / fig.dpi                     # inches

# (C) PN-category enrichment vs proteome, right of the PN branch key; top-aligned with the heatmap
MARK_W_IN, MARK_GAP_IN = 0.075, 0.035                              # branch square (inches) and gap to the grid
ypad_pt = (MARK_W_IN + MARK_GAP_IN) * 72 + 2.5 if SHOW_BRANCH_MARKERS else 3
def _text_w_in(s):
    tt = fig.text(0, 0, s, fontsize=7); w = tt.get_window_extent(rend).width / fig.dpi; tt.remove(); return w
C_COL = 0.22
C_W = C_COL * len(SPEC_ORDER)
C_H = ROW_H * (len(term_order) + 0.2)                             # ylim spans n + 0.2 rows
C_Y = HM_Y + HM_H - C_H
C_X = leg_right + 0.30 + max(_text_w_in(t) for t in term_order) + ypad_pt / 72
axc = fig.add_axes(IN(C_X, C_Y, C_W, C_H))
xs = {s: i for i, s in enumerate(SPEC_ORDER)}; ys = {t: i for i, t in enumerate(term_order)}
dot_size = lambda n: 8 + 2.2 * n
for _, r in shown.iterrows():
    axc.scatter(xs[r['cluster']], ys[r['label']], s=dot_size(r['n_in_cluster']), c=[min(-np.log10(r['fdr']), FMAX)],
                cmap=HEAT_CMAP, vmin=0, vmax=FMAX, edgecolors='0.2', linewidths=0.5, zorder=3)
axc.set_xticks(range(len(SPEC_ORDER)))
axc.set_xticklabels([SPEC_LABEL[s] for s in SPEC_ORDER], rotation=45, ha='right', rotation_mode='anchor', fontsize=7)
axc.set_yticks(range(len(term_order))); axc.set_yticklabels(term_order, fontsize=7)
axc.set_xlim(-0.6, len(SPEC_ORDER) - 0.4); axc.set_ylim(len(term_order) - 0.4, -0.6)
axc.grid(True, color='0.92', lw=0.5, zorder=0); axc.set_axisbelow(True)
x_unit = C_W / (len(SPEC_ORDER) - 0.4 + 0.6); y_unit = C_H / (len(term_order) - 0.4 + 0.6)
axc.tick_params(axis='x', length=0, pad=3)
axc.tick_params(axis='y', length=0, pad=ypad_pt)
if SHOW_BRANCH_MARKERS:
    for t, row in rows_df.iterrows():
        w_ = MARK_W_IN / x_unit; h_ = MARK_W_IN / y_unit
        axc.add_patch(Rectangle((-0.6 - MARK_GAP_IN / x_unit - w_, ys[t] - h_ / 2), w_, h_, facecolor=row['marker_color'],
                                lw=0, clip_on=False))
# -log10 FDR colour bar and dot-size key, right of the grid
cax2 = fig.add_axes(IN(C_X + C_W + 0.10, C_Y + C_H - 0.85, 0.07, 0.85))
cb2 = fig.colorbar(mpl.cm.ScalarMappable(cmap=HEAT_CMAP, norm=mpl.colors.Normalize(0, FMAX)), cax=cax2)
cb2.set_ticks([0, 2, 4, 6]); cb2.set_ticklabels(['0', '2', '4', f'\u2265{FMAX}']); cb2.outline.set_linewidth(0.5)
cax2.tick_params(length=2, width=0.5, labelsize=7); cb2.set_label('-log10 FDR', fontsize=7, labelpad=2)
size_h = [axc.scatter([], [], s=dot_size(n), c='0.6', edgecolors='0.2', linewidths=0.5) for n in (3, 10, 30)]
fig.legend(size_h, ['3', '10', '30'], title='n in cluster', loc='upper left', bbox_to_anchor=((C_X + C_W + 0.02) / FW, (C_Y + C_H - 1.05) / FH),  # colour bar spans the top 0.85 in
           frameon=False, fontsize=7, title_fontsize=7, labelspacing=0.9, borderaxespad=0, handletextpad=0.6, alignment='left')

# ---------------- text placed from rendered extents ----------------
fig.canvas.draw(); rend = fig.canvas.get_renderer(); inv = fig.transFigure.inverted()
ylab_left = min(inv.transform(t.get_window_extent(rend))[0, 0] for t in axc.get_yticklabels()) * FW   # inches
title_y = inv.transform(ax_hm.title.get_window_extent(rend))[0, 1] * FH
c_title_y = C_Y + C_H + 0.10                                      # panel-C title sits just above its grid
_exc_n = sorted(shown.loc[shown['n_min_exception'], 'n_in_cluster'].unique())
_exc_note = f'; {DAGGER}n = {", ".join(map(str, _exc_n))}' if (len(_exc_n) and DAGGER) else ''
fig.text(ylab_left / FW, c_title_y / FH, PANEL_TITLE + (_exc_note and f' ({_exc_note.strip("; ")})'),
         ha='left', va='bottom', fontsize=7)
fig.text(0.02 / FW, (title_y + 0.10) / FH, 'A', fontsize=8, fontweight='bold', ha='left', va='top')
fig.text((ylab_left - 0.18) / FW, (c_title_y + 0.10) / FH, 'B', fontsize=8, fontweight='bold', ha='left', va='top')

OUT_BASE = os.path.join(OUT, FIG_NAME)
for ext in ('png', 'svg', 'pdf'):
    fig.savefig(f'{OUT_BASE}.{ext}', dpi=300, bbox_inches='tight', pad_inches=0.04)
print(f'PN N={len(df_pn)}; background={len(bg)} ({(bg.pn_branch != "non-pn").sum()} PN); '
      f'panel C: {len(shown)} dots, {len(term_order)} {lvl_name}s shown ({(~sel.shown_in_panel).sum()} significant dots hidden); '
      f'saved {OUT_BASE}.png/.svg/.pdf')
