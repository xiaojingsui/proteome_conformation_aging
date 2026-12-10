# helper functions used to draw the panels (rcParams as in Fig3D_30S_activity_Fig1style.py)
import numpy as np, textwrap, matplotlib.pyplot as plt
from matplotlib.lines import Line2D
TXT, INK, LW = '#262626', '#030405', 0.75
XLBL = 'Log$_2$ (fold enrichment)'
RED, GREY = '#C0392B', '#CACED2'

def wrap(s, n=24): return '\n'.join(textwrap.wrap(s, n, break_long_words=False)) if len(s) > n else s


def fit_axes(fig, axes_list, ax_w, ax_h, x0_pad=0.05, gap=0.3, bottom=0.42):
    """Measure y-tick-label widths and lay axes out left->right so labels never clip."""
    fig.canvas.draw(); r = fig.canvas.get_renderer(); W, H = fig.get_size_inches()
    x = x0_pad
    for ax in axes_list:
        lw = max(t.get_window_extent(r).width for t in ax.get_yticklabels()) / fig.dpi
        left = x + lw + 0.06
        ax.set_position([left/W, bottom/H, ax_w/W, ax_h/H])
        x = left + ax_w + gap
    return x


def go_bars(ax, df, fill, xmax=5, nwrap=24):
    df = df.sort_values('log2FE', ascending=True)
    y = np.arange(len(df))
    ax.barh(y, df['log2FE'], height=0.68, color=fill, edgecolor=INK, linewidth=LW, zorder=2)
    for yi, (v, n) in enumerate(zip(df['log2FE'], df['Observed Count'])):
        ax.annotate(f'{int(n)}', (v, yi), xytext=(2, 0), textcoords='offset points', ha='left', va='center', fontsize=6, color=TXT)
    ax.set_yticks(y); ax.set_yticklabels([wrap(t, nwrap) for t in df['Term label']], linespacing=0.95)
    ax.tick_params(axis='y', length=0)
    ax.set_xlim(0, xmax); ax.set_xticks(range(0, xmax + 1)); ax.set_ylim(-0.6, len(df) - 0.4)
    ax.set_xlabel(XLBL, labelpad=2)
    return df


def build7B(W, H=3.0, left_in=None):
    fig = plt.figure(figsize=(W, H), dpi=100)
    ax = fig.add_axes([0.45, 0.14, 0.38, 0.75])
    area = lambda n: max(14, 6 + 110 * n / 443)        # floor so n=1-2 stay visible
    ax.axvline(1, color='#999999', linestyle=(0, (4, 4)), linewidth=LW, zorder=1)
    for i, r in h.iterrows():
        lim = bool(r.limited_in_adult_soma)
        ax.scatter(r.fold_enrichment, i, s=area(r.n_altered), facecolor='white' if lim else (RED if r.significant else GREY),
                   edgecolor=INK, linewidth=LW, zorder=3)
    ax.set_yticks(range(len(h))); ax.set_yticklabels(h['label_B'].str.replace('\\n', '\n'), linespacing=0.95)
    ax.tick_params(axis='y', length=0)
    ax.set_xlim(0, 1.5); ax.set_xticks([0, 0.5, 1.0, 1.5]); ax.set_xticklabels(['0', '0.5', '1.0', '1.5'])
    ax.set_ylim(-0.7, len(h) - 0.3); ax.set_xlabel('Fold enrichment vs. proteome', labelpad=2)
    ax.text(1.04, -0.45, 'expected', fontsize=6, color='#777777', ha='left', va='center')
    ax.set_title('Hallmarks of aging', pad=4)
    right = fit_axes(fig, [ax], ax_w=1.5, ax_h=2.25, x0_pad=0.12)
    hs = [Line2D([], [], marker='o', ls='none', mfc='white', mec=INK, mew=LW, ms=np.sqrt(area(n))) for n in (50, 200, 440)]
    leg1 = ax.legend(hs, ['50', '200', '440'], title='n altered', loc='upper left', bbox_to_anchor=(1.03, 1.0), frameon=False,
                     labelspacing=1.0, handletextpad=0.6, borderpad=0, title_fontsize=7); leg1._legend_box.align = 'left'; ax.add_artist(leg1)
    hc = [Line2D([], [], marker='o', ls='none', mfc=c, mec=INK, mew=LW, ms=5) for c in (RED, GREY, 'white')]
    leg2 = ax.legend(hc, ['Enriched (FDR < 0.05)', 'Not enriched', 'n < 3 (limited in\nadult soma)'], loc='upper left', bbox_to_anchor=(1.03, 0.5),
                     frameon=False, handletextpad=0.4, borderpad=0, labelspacing=0.6)
    fig.text(0.02/W, 1 - 0.02/H, 'B', fontsize=12, color=INK, ha='left', va='top')
    fig.canvas.draw(); r_ = fig.canvas.get_renderer()
    need = max(leg1.get_window_extent(r_).x1, leg2.get_window_extent(r_).x1) / fig.dpi + 0.08
    return fig, need
