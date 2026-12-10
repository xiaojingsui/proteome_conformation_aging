"""Fig 7B (two-state red/grey version) -- driver for Fig7B_panel_functions.build7B.

Fig7B_panel_functions.py defines build7B() and expects a module-level DataFrame `h` holding the panel values. This
driver loads the values table, sets `h` and calls build7B. Output: Fig7B_hallmarks_Fig1style.svg/.pdf (4.72 x 3.00 in).

Inputs: values/Fig7_hallmarks_conformation_values.csv (same values as values/Fig7B_hallmarks_Fig1style_values.csv).
Run from the Figure7/ folder:  python Fig7B_Fig1style_driver.py
"""
import os, sys, pandas as pd, matplotlib
os.chdir(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.getcwd())
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import Fig7B_panel_functions as pf

# rcParams as in Fig3D_30S_activity_Fig1style.py
plt.rcParams.update({'font.family': 'Arial', 'font.size': 7, 'axes.labelsize': 7, 'xtick.labelsize': 7, 'ytick.labelsize': 7,
                     'axes.titlesize': 7, 'legend.fontsize': 7, 'text.color': pf.TXT, 'axes.labelcolor': pf.TXT,
                     'xtick.color': pf.TXT, 'ytick.color': pf.TXT, 'axes.edgecolor': pf.INK, 'axes.linewidth': pf.LW,
                     'xtick.major.width': pf.LW, 'ytick.major.width': pf.LW, 'xtick.direction': 'out', 'ytick.direction': 'out',
                     'axes.spines.top': False, 'axes.spines.right': False, 'svg.fonttype': 'none', 'pdf.fonttype': 42})

h = pd.read_csv('values/Fig7_hallmarks_conformation_values.csv')
h = h.sort_values('n_altered', ascending=True).reset_index(drop=True)   # smallest at bottom row 0 -> PN on top
pf.h = h                                                                  # build7B reads the module-level `h`

fig, need = pf.build7B(4.72)
if need > 4.72:                                                           # widen once if the legends run off the canvas
    plt.close(fig); fig, need = pf.build7B(need)
fig.savefig('Fig7B_hallmarks_Fig1style.svg'); fig.savefig('Fig7B_hallmarks_Fig1style.pdf')
print('saved Fig7B_hallmarks_Fig1style.svg/.pdf; width used', round(fig.get_size_inches()[0], 2), 'in')
