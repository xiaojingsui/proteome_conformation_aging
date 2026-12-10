"""
Figure 3D - 30S proteasome activity in aging (day 1, 6, 9), redrawn in Figure 1 house style
with editable-text SVG.

Band quantification
  Fig3D_upstream_20250208_rpn-11-htbh_ptsm_activity_assay_Activity_plot-30S.ipynb
  Data file read by that notebook (not included; the normalized values used here are copied from its output):
      purified_ptsm_gel_analysis_aging.xlsx
  Pipeline (cells 4-13): native-PAGE band volumes ("Norm. Rolling Volume", Image Lab) for the 30S band in
  the Me4BodipyFL-Ahx3Leu3VS (cy3) and Coomassie channels; activity = cy3 / Coomassie per lane; each lane
  divided by the mean of the day-1 lanes. Lanes used: D1_r2, D1_r3, D6_r1, D6_r2, D9_r1, D9_r4
  (D9_r2 excluded in the notebook as low-abundance/noisy; two lanes per day kept so days are comparable).
  Cell 22 draws the panel (seaborn barplot + statannot, independent t-tests D1 vs D6 and D1 vs D9).

Here: bars = mean, error bars = s.e.m. (n = 2 lanes per day), independent two-sample t-test
(scipy.stats.ttest_ind, equal variances, as statannot 't-test_ind'); ns P >= 0.05, *P < 0.05, **P < 0.01.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from scipy.stats import ttest_ind

OUT_DIR = Path('.')
OUT_STEM = 'Fig3D_30S_activity_Fig1style'

# ---------------------------------------------------------------- Figure 1 house style
TXT, INK, LW = '#262626', '#030405', 0.75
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
# Fig 1 bar fills (panels C/E): reference grey, D6, D9
PAL = {'D1': '#C8C7C7', 'D6': '#B4CBCC', 'D9': '#72A19F'}

# ---------------------------------------------------------------- data (30S, normalized cy3/Coomassie ratio)
# copied from the stored output of cell 13 ('df_4', row position == '30S') of the source notebook
SRC = pd.DataFrame({'sample': ['D1_r2', 'D1_r3', 'D6_r1', 'D6_r2', 'D9_r1', 'D9_r4'],
                    'value':  [0.957206, 1.042794, 0.698212, 0.751077, 0.575478, 0.644453]})
SRC['day'] = SRC['sample'].str.split('_').str[0]
SRC.to_csv(OUT_DIR / f'{OUT_STEM}_source_values.csv', index=False)

days = ['D1', 'D6', 'D9']
summ = SRC.groupby('day')['value'].agg(mean='mean', sd='std', n='count').reindex(days)
summ['sem'] = summ['sd'] / np.sqrt(summ['n'])


def stars(p):
    return '****' if p < 1e-4 else '***' if p < 1e-3 else '**' if p < 1e-2 else '*' if p < 0.05 else 'ns'


rows = []
for d in ['D6', 'D9']:
    a = SRC.loc[SRC.day == 'D1', 'value']; b = SRC.loc[SRC.day == d, 'value']
    t, p = ttest_ind(a, b, equal_var=True)
    rows.append(dict(comparison=f'D1 vs {d}', mean_D1=a.mean(), mean_other=b.mean(),
                     pct_change=100 * (b.mean() / a.mean() - 1), t=t, P=p, symbol=stars(p)))
stats = pd.DataFrame(rows)
summ.to_csv(OUT_DIR / f'{OUT_STEM}_summary.csv')
stats.to_csv(OUT_DIR / f'{OUT_STEM}_statistics.csv', index=False)
print(summ.round(4).to_string()); print(stats.round(4).to_string(index=False))

# ---------------------------------------------------------------- figure (axes 1.0 x 1.0 in, as the other Fig 1-style panels)
W, H = 1.60, 1.72
fig = plt.figure(figsize=(W, H))
ax = fig.add_axes([0.48 / W, 0.28 / H, 1.0 / W, 1.0 / H])
bw = 0.6
for i, d in enumerate(days):
    ax.bar(i, summ.loc[d, 'mean'], width=bw, color=PAL[d], edgecolor=INK, linewidth=LW, zorder=2)
    ax.errorbar(i, summ.loc[d, 'mean'], yerr=summ.loc[d, 'sem'], fmt='none', ecolor=INK,
                elinewidth=LW, capsize=1.5, capthick=LW, zorder=3)

# significance brackets, D1 vs D6 (lower) and D1 vs D9 (upper); 0.75 pt, short legs, symbol centred above
for (j, d), y in zip(enumerate(['D6', 'D9'], start=1), [1.14, 1.30]):
    ax.plot([0, 0, j, j], [y - 0.025, y, y, y - 0.025], color=TXT, linewidth=LW,
            solid_capstyle='butt', clip_on=False)
    sym = stats.loc[stats.comparison == f'D1 vs {d}', 'symbol'].item()
    ax.annotate(sym, (j / 2, y), xytext=(0, 0.5 if sym != 'ns' else 1.2), textcoords='offset points',
                ha='center', va='bottom', fontsize=7, color=INK, annotation_clip=False)

ax.set_xlim(-0.6, 2.6)
ax.set_xticks(range(3))
ax.set_xticklabels(days)
ax.set_ylim(0, 1.48)
ax.set_yticks([0, 0.5, 1.0])
ax.set_yticklabels(['0', '0.5', '1.0'])
ax.spines['left'].set_bounds(0, 1.25)
ax.set_ylabel('Relative intensity\n(normalized to abundance)', labelpad=2)
ax.set_title('30S activity', pad=4, color=TXT)
fig.text(0.02 / W, 1 - 0.02 / H, 'D', fontsize=12, color=INK, ha='left', va='top')

fig.savefig(OUT_DIR / f'{OUT_STEM}.svg', format='svg')
fig.savefig(OUT_DIR / f'{OUT_STEM}.pdf', format='pdf')
fig.savefig(OUT_DIR / f'{OUT_STEM}_preview.png', dpi=300)
