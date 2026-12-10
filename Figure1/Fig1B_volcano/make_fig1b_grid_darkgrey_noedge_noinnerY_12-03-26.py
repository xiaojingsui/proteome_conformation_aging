"""Fig 1B 2x3 volcano grid, styling revision of make_fig1b_grid_darkgrey_noedge_12-02-26.py:
y tick numbers removed on the middle and right columns (shared 0-35 scale; the left column keeps them).
Otherwise identical: dark-grey (#404040) significant non-PN dots, no dot outline; built from captured_layers.pkl
(see make_fig1b_grid_10-16-26.py for the two steps)."""
import pickle, re, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt, seaborn as sns
from pathlib import Path

sns.set(font_scale=1); sns.set_style('white'); sns.set_palette('muted')
plt.rcParams['svg.fonttype'] = 'none'; plt.rcParams['font.family'] = 'Arial'
plt.rcParams.update({'mathtext.fontset': 'custom', 'mathtext.rm': 'Arial', 'mathtext.it': 'Arial:italic',
                     'mathtext.bf': 'Arial:bold', 'mathtext.sf': 'Arial', 'mathtext.default': 'regular'})
cap = pickle.load(open('captured_layers.pkl', 'rb'))
DOT_COLORS = {'black': '#404040'}
import os
DOT_SIZE = float(os.environ.get('DOT_SIZE', '3'))   # 12-02-26: dot size (pt^2) reduced from the captured s=5   # 12-02-26: Sig (non-PN) dots black -> dark grey; all dots drawn without edge (edgecolor='none')
def dedup_last(x, y):
    df = pd.DataFrame({'x': x, 'y': y})
    df = df[np.isfinite(df.x) & np.isfinite(df.y)]
    return df.drop_duplicates(keep='last')  # keeps last-drawn copy -> identical render for opaque dots


cols = [('pk', 'Conformation\n(Peptides)'), ('solubility', 'Solubility\n(Proteins)'), ('total', 'Total\n(Proteins)')]
rows = ['d6', 'd9']
pval_thres, fc_thres = 0.05, 2
AW, AH = 1.2 * (0.9 - 0.125), 1.2 * (0.88 - 0.11)
LM, HG, VG, TM, BM, RM = 0.42, 0.30, 0.44, 0.30, 0.34, 0.95
FW = LM + 3 * AW + 2 * HG + RM
FH = TM + 2 * AH + VG + BM
def build(raster=False):
    fig = plt.figure(figsize=(FW, FH))
    axes = {}
    for r, day in enumerate(rows):
        for c, (frac, title) in enumerate(cols):
            x0 = (LM + c * (AW + HG)) / FW
            y0 = (BM + (1 - r) * (AH + VG)) / FH
            ax = fig.add_axes([x0, y0, AW / FW, AH / FH])
            axes[(r, c)] = ax
            for lyr in cap[f'{frac}_volcano_pn_{day}.svg']:
                d = dedup_last(lyr['x'], lyr['y'])
                col = DOT_COLORS.get(lyr['color'], lyr['color'])
                sns.scatterplot(x=d.x.values, y=d.y.values, color=col, alpha=1, s=DOT_SIZE,
                                edgecolor='none', linewidth=0,
                                label=lyr['label'], rasterized=raster, ax=ax, legend=False)
            ax.set_xlim(-10, 10); ax.set_ylim(0, 35)
            ax.set_xticks(np.arange(-10, 11, step=5)); ax.set_yticks(np.arange(0, 36, step=5))
            ax.xaxis.set_tick_params(which='both', bottom=True, top=False)
            ax.yaxis.set_tick_params(which='both', left=True, right=False)
            ax.tick_params(axis='both', which='major', labelsize=7, length=2, width=0.75, color='black', direction='out')
            ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
            for sp in ax.spines.values(): sp.set_linewidth(0.5)
            ax.set_xlabel(rf'Log$_2$ ({day.upper()}/D1)', fontsize=7, labelpad=2)
            if c == 0:
                ax.set_ylabel(r'–log$_{10}$ (adj p-val)', fontsize=7, labelpad=2.5)
            else:
                ax.set_ylabel('')
                ax.set_yticklabels([])   # 12-03-26: shared y scale -> tick numbers only on the left column
            l2 = np.log2(fc_thres)
            for xv in (l2, -l2): ax.axvline(x=xv, color='grey', linestyle='--', linewidth=0.75, alpha=1)
            ax.axhline(y=-np.log10(pval_thres), color='grey', linestyle='--', linewidth=0.75, alpha=1)
            if r == 0:
                ax.set_title(title, fontsize=7, pad=4)
            if ax.get_legend(): ax.get_legend().remove()
    axes[(0, 2)].legend(bbox_to_anchor=(1.05, 1), loc='upper left', borderaxespad=0, title=None, frameon=False, fontsize=7)
    return fig

def merge_text(s):
    n = {'texts': 0, 'before': 0, 'after': 0}
    def repl(m):
        spans = re.findall(r'<tspan x="([^"]+)" y="([^"]+)" style="([^"]+)">(.*?)</tspan>', m.group(1), re.S)
        if len(spans) < 2: return m.group(0)
        spans = sorted(spans, key=lambda t: float(t[0]))      # reading order
        runs = []
        for x, y, st, t in spans:
            if runs and runs[-1]['y'] == y and runs[-1]['st'] == st: runs[-1]['t'] += t
            else: runs.append(dict(x=x, y=y, st=st, t=t))
        n['texts'] += 1; n['before'] += len(spans); n['after'] += len(runs)
        inner = ''.join(f'<tspan x="{r["x"]}" y="{r["y"]}" style="{r["st"]}">{r["t"]}</tspan>' for r in runs)
        return f'<text xml:space="preserve">{inner}</text>'
    return re.sub(r'<text>(\s*<tspan.*?)</text>', repl, s, flags=re.S), n


if __name__ == '__main__':
    out = Path('.'); SZ = ('%g' % DOT_SIZE).replace('.', 'p')
    for raster, fn, dpi in [(False, f'Fig1B_volcano_grid_darkgrey_noedge_noinnerY_s{SZ}.svg', None), (True, f'Fig1B_volcano_grid_darkgrey_noedge_noinnerY_s{SZ}_rasterdots.svg', 600)]:
        fig = build(raster)
        fig.savefig(out / fn, bbox_inches='tight', **({'dpi': dpi} if dpi else {}))
        if not raster: fig.savefig(out / f'Fig1B_volcano_grid_darkgrey_noedge_noinnerY_s{SZ}.png', bbox_inches='tight', dpi=300)
        plt.close(fig)
        s, n = merge_text((out / fn).read_text()); (out / fn).write_text(s); print(fn, n)
