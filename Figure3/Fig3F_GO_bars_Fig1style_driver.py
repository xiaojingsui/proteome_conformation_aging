"""
Fig 3F - GO enrichment bars (BP left, CC right) for proteins with increased proteasome association
in aging (purified proteasome, day 9 vs day 1, >= 1.5-fold, FDR <= 0.05), Figure 1 house style.

Driver for the plotting functions in Fig3F_panel_functions.py (go_bars, fit_axes, wrap); the plotted values are
read from Fig3F_GO_bars_Fig1style_values.csv. Panel size 4.78 x 2.35 in; bar fill #F7B8B7 ('More bound' colour
of Fig 3E / proteasome-interaction set of Fig 3G); observed counts at bar ends.

Values: Table S2, sheet GO_enrichment, rows tagged 'Fig 3F' (PANTHER over-representation test, C. elegans
genome reference list; FDR = Benjamini-Hochberg). The PANTHER result files were assembled by
Fig3F_upstream_20251010_GO_analysis_ptsm_interactor_aging_lollipop_corrected_by_WCL.ipynb, from the gene
lists exported by Fig3E_3G_20260115_aging_purified_proteasome_volcano_venn.ipynb (sig_up_uniprot_for_go.txt).
"""
import sys, pathlib
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from Fig3F_panel_functions import go_bars, fit_axes, TXT, INK, LW   # noqa: E402

# Figure 1 house style (same rcParams as Fig3D_30S_activity_Fig1style.py)
mpl.rcParams.update({
    'svg.fonttype': 'none', 'pdf.fonttype': 42,
    'font.family': 'Arial', 'font.size': 7, 'axes.labelsize': 7, 'axes.titlesize': 7,
    'xtick.labelsize': 7, 'ytick.labelsize': 7, 'legend.fontsize': 7,
    'text.color': TXT, 'axes.labelcolor': TXT, 'xtick.color': INK, 'ytick.color': INK,
    'xtick.labelcolor': TXT, 'ytick.labelcolor': TXT, 'axes.edgecolor': TXT, 'axes.linewidth': LW,
    'xtick.major.size': 2, 'ytick.major.size': 2, 'xtick.major.width': LW, 'ytick.major.width': LW,
    'xtick.major.pad': 1.5, 'ytick.major.pad': 1.5, 'xtick.direction': 'out', 'ytick.direction': 'out',
    'axes.spines.top': False, 'axes.spines.right': False, 'savefig.transparent': True,
})

FILL = '#F7B8B7'
W, H = 4.78, 2.35
OUT_STEM = 'Fig3F_GO_bars_Fig1style'

vals = pd.read_csv(HERE / 'Fig3F_GO_bars_Fig1style_values.csv')
bp = vals[vals['panel'] == 'BP']
cc = vals[vals['panel'] == 'CC']

fig = plt.figure(figsize=(W, H), dpi=100)
ax_bp = fig.add_axes([0.3, 0.2, 0.2, 0.7])
ax_cc = fig.add_axes([0.7, 0.2, 0.2, 0.7])
go_bars(ax_bp, bp, FILL, xmax=5)
go_bars(ax_cc, cc, FILL, xmax=5)
ax_bp.set_title('Biological process', pad=3)
ax_cc.set_title('Cellular component', pad=3)
# lay the two axes out left -> right so wrapped GO-term labels never clip
ax_h = H - 0.42 - 0.25
fit_axes(fig, [ax_bp, ax_cc], ax_w=1.0, ax_h=ax_h, x0_pad=0.05, gap=0.3, bottom=0.42)

for ext in ('svg', 'pdf'):
    fig.savefig(HERE / f'{OUT_STEM}.{ext}')
fig.savefig(HERE / f'{OUT_STEM}_preview.png', dpi=200)
print('wrote', OUT_STEM + '.{svg,pdf} and _preview.png')
