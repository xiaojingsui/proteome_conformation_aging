"""Fig 7A + 7B - hallmarks of aging among proteins with age-altered conformation (WT day 9 vs day 1).

Draws both panels from values/Fig7_hallmarks_conformation_values.csv, using the hub-and-spoke layout of
related_hallmark_analyses/make_hallmark_wheel_svg.py. Spacing and text positions may differ slightly from the
final figure panel; the plotted numbers are those of the values table.

Panel A: 12 hallmark circles around a hub; circle area ~ n_altered; red = enriched (FDR < 0.05, PN only), grey = not
         enriched, open dashed = n < 3 (limited in adult soma).
Panel B: fold enrichment vs. proteome (dashed line at 1), dot size ~ n_altered, colour = -log10(adj-p)
         (column neglog10_adjp_colour).
"""
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from matplotlib.lines import Line2D
import matplotlib.colors as mcolors

TXT, INK, LW = '#262626', '#030405', 0.75
RED, RED_EDGE, GREY, GREY_EDGE = '#c0392b', '#7d1f16', '#cbcdd3', '#9a9ea3'
plt.rcParams.update({'font.family': 'Arial', 'font.size': 7, 'svg.fonttype': 'none', 'pdf.fonttype': 42,
                     'axes.linewidth': LW, 'xtick.major.width': LW, 'ytick.major.width': LW})

h = pd.read_csv('values/Fig7_hallmarks_conformation_values.csv')

# ---- panel A: hub-and-spoke wheel; positions (pt) as in related_hallmark_analyses/make_hallmark_wheel_svg.py
POS = {'Loss of proteostasis (PN)': (187.7, 65.8, 't'), 'Altered intercellular communication': (237.7, 79.2, 'r'),
       'Mitochondrial dysfunction': (274.2, 115.8, 'r'), 'Genomic instability': (287.6, 165.7, 'r'),
       'Epigenetic alterations': (274.2, 215.6, 'r'), 'Chronic inflammation': (237.7, 252.1, 'r'),
       'Dysbiosis': (187.7, 265.5, 'b'), 'Disabled macroautophagy': (137.8, 252.1, 'l'),
       'Deregulated nutrient sensing': (101.3, 215.6, 'l'), 'Stem cell exhaustion': (87.9, 165.7, 'l'),
       'Cellular senescence': (101.3, 115.8, 'l'), 'Telomere attrition': (137.8, 79.2, 'l')}
HUB = (187.7, 165.7, 26.4)
radius = lambda n: 9.0 + 18.3 * np.sqrt(n / 443.0)       # r(443)=27.3 pt, r(1)=9.9 pt

fig = plt.figure(figsize=(7.5, 3.6), dpi=100)
axA = fig.add_axes([0.0, 0.0, 0.52, 1.0]); axA.set_aspect('equal'); axA.axis('off')
axA.set_xlim(-45, 420); axA.set_ylim(300, 30)
for _, r in h.iterrows():
    x, y, side = POS[r.hallmark]; rad = radius(r.n_altered)
    axA.plot([HUB[0], x], [HUB[1], y], color='#c2c5ca', lw=LW, zorder=1)
    lim = bool(r.limited_in_adult_soma)
    fc, ec, ls = ('#f6f7f8', '#808285', (0, (2, 2))) if lim else ((RED, RED_EDGE, '-') if r.significant else (GREY, GREY_EDGE, '-'))
    axA.add_patch(Circle((x, y), rad, facecolor=fc, edgecolor=ec, lw=LW, ls=ls, zorder=3))
    axA.text(x, y, str(int(r.n_altered)), ha='center', va='center', fontsize=7, color='#33363a', zorder=4,
             fontweight='bold' if r.significant else 'normal')
    lab = r.label_A.replace('\\n', '\n')
    off = rad + 4
    if side == 'r':   axA.text(x + off, y, lab, ha='left', va='center', fontsize=6.5, color='#43464b', linespacing=1.0)
    elif side == 'l': axA.text(x - off, y, lab, ha='right', va='center', fontsize=6.5, color='#43464b', linespacing=1.0)
    elif side == 't': axA.text(x, y - off, lab, ha='center', va='bottom', fontsize=6.5, color='#7d1f16', fontweight='bold')
    else:             axA.text(x, y + off, lab, ha='center', va='top', fontsize=6.5, color='#43464b')
axA.add_patch(Circle(HUB[:2], HUB[2], facecolor='#f5efe6', edgecolor='#8a7a63', lw=LW, zorder=3))
axA.text(HUB[0], HUB[1] - 5, 'Aging', ha='center', va='center', fontsize=7, color='#5a4a33', fontweight='bold')
axA.text(HUB[0], HUB[1] + 7, '$\\it{C. elegans}$\nproteome', ha='center', va='center', fontsize=5.5, color='#7a6a53', linespacing=1.0)
fig.text(0.01, 0.97, 'A', fontsize=12, fontweight='bold', color=INK, va='top')

# ---- panel B: fold enrichment dot plot (continuous -log10(adj-p) colour)
hb = h.sort_values('n_altered', ascending=True).reset_index(drop=True)
axB = fig.add_axes([0.70, 0.17, 0.20, 0.70])
cmap = mcolors.LinearSegmentedColormap.from_list('enrichment', ['#d9dce0', '#c0392b']); norm = mcolors.Normalize(0, 2)
area = lambda n: max(14, 6 + 110 * n / 443)
axB.axvline(1, color='#999999', ls=(0, (4, 4)), lw=LW, zorder=1)
for i, r in hb.iterrows():
    lim = bool(r.limited_in_adult_soma)
    axB.scatter(r.fold_enrichment, i, s=area(r.n_altered), facecolor='white' if lim else cmap(norm(r.neglog10_adjp_colour)),
                edgecolor=INK, lw=LW, ls=(0, (2, 2)) if lim else '-', zorder=3)
axB.set_yticks(range(len(hb))); axB.set_yticklabels(hb['label_B'].str.replace('\\n', '\n'), fontsize=7, color=TXT, linespacing=0.95)
axB.tick_params(axis='y', length=0); axB.set_xlim(0, 1.4); axB.set_xticks([0.25, 0.5, 0.75, 1.0, 1.25])
axB.set_xticklabels(['0.25', '0.50', '0.75', '1.00', '1.25'], fontsize=7, color=TXT)
axB.set_ylim(-0.7, len(hb) - 0.3); axB.set_xlabel('Fold enrichment vs. proteome', fontsize=7, color=TXT)
axB.text(1.03, -0.5, 'expected', fontsize=6, color='#777777', ha='left', va='center')
for s in ('top', 'right'): axB.spines[s].set_visible(False)
hs = [Line2D([], [], marker='o', ls='none', mfc='white', mec=INK, mew=LW, ms=np.sqrt(area(n))) for n in (50, 200, 440)]
leg = axB.legend(hs, ['50', '200', '440'], title='n altered', loc='upper left', bbox_to_anchor=(1.02, 1.0), frameon=False,
                 labelspacing=1.0, borderpad=0, title_fontsize=7, fontsize=7); axB.add_artist(leg)
cax = fig.add_axes([0.915, 0.17, 0.012, 0.22])
cb = fig.colorbar(plt.cm.ScalarMappable(cmap=cmap, norm=norm), cax=cax, ticks=[0, 1, 2]); cb.outline.set_linewidth(LW)
cb.ax.tick_params(labelsize=7, width=LW); cb.set_label('\u2013log10\n(adj-p)', fontsize=7, color=TXT, labelpad=2)
fig.text(0.60, 0.97, 'B', fontsize=12, fontweight='bold', color=INK, va='top')
fig.savefig('Fig7AB_hallmarks.svg'); fig.savefig('Fig7AB_hallmarks.pdf'); fig.savefig('Fig7AB_hallmarks.png', dpi=200)
print('saved Fig7AB_hallmarks.svg/.pdf/.png')
