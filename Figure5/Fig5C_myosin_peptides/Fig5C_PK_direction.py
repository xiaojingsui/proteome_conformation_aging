"""
Figure 5C - myosin (UNC-54) peptides with significantly altered PK accessibility, myosin-ts vs WT,
four biological replicates, coloured so that colour encodes DIRECTION of PK accessibility and matches
panel D (red #BE1E2D = more PK accessible in myosin-ts, blue #2E3092 = less PK accessible).

Values: per-replicate TO-corrected log2(myosin-ts_rN / mean WT)  (`corrected_log2_fc_comparedby_wt_T_pk_ts_T_rN`),
oriented by peptide type exactly as in Fig 5B and the Methods:
  semi-tryptic (bold, PK site numbered)  -> value as is   (more product = more PK cleavage)
  fully tryptic                          -> -value        (less intact peptide = more PK cleavage)
so > 0 = more PK accessible in myosin-ts for every row. Colour scale -3..3 (matches panel G).

Layout coordinates (pt) match the panel's slot on the figure page.
Input: Fig5C_myosin_replicates.csv (pass --rebuild to regenerate it from the notebook pipeline via
Fig5B_PK_oriented_volcano.run_pipeline). Outputs: Fig5C_PK_direction.svg / .pdf / .png
"""
import sys
import numpy as np, pandas as pd, matplotlib as mpl, matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Rectangle, FancyArrowPatch

RED, BLUE = '#BE1E2D', '#2E3092'          # panel D key colours
INK, TXT, GREY = '#030405', '#262626', '#6E6F71'
TCOL = {15: '#87788F', 25: '#855BA5'}
CMAP = LinearSegmentedColormap.from_list('pk_access', [BLUE, '#FFFFFF', RED])
VMAX = 3      # same +/-3 range as the panel G colour scales (was 4 in the BrBG version)
# rows: (temperature, peptide, label-left, superscript, label-right, semi-tryptic?)
ROWS = [(15, 'K.KVTLEDQIVQ.T', 'K.KVTLEDQIVQ', '220', '.T', True),
        (25, 'R.EQVLEDQSK.P', 'R.EQVLEDQSK.P', '', '', False),
        (25, 'R.LPIYTDSCAR.M', 'R.LPIYTDSCAR.M', '', '', False),
        (25, 'Y.FAAVGASQQEGGAEVDPNK.K', 'Y', '189', '.FAAVGASQQEGGAEVDPNK.K', True),
        (25, 'K.KVTLEDQIVQ.T', 'K.KVTLEDQIVQ', '220', '.T', True),
        (25, 'K.VTLEDQIVQ.T', 'K.VTLEDQIVQ', '220', '.T', True),
        (25, 'K.QGEAHFA.M', 'K.QGEAHFA', '578', '.M', True),
        (25, 'K.QLSELNDQLADNEDRTADVQR.A', 'K.QLSELNDQLADNEDRTADVQR.A', '', '', False),
        (25, 'K.SRLVGDLDDAQVDVER.A', 'K.SRLVGDLDDAQVDVER.A', '', '', False)]

def build_data(out='Fig5C_myosin_replicates.csv'):
    import importlib.util
    spec = importlib.util.spec_from_file_location('f5b', 'Fig5B_PK_oriented_volcano.py')
    f5b = importlib.util.module_from_spec(spec); spec.loader.exec_module(f5b)
    U = f5b.run_pipeline().drop_duplicates('peptidesequence').set_index('peptidesequence')
    rec = []
    for T, pep, *_ in ROWS:
        raw = U.loc[pep, [f'corrected_log2_fc_comparedby_wt_{T}_pk_ts_{T}_r{i}' for i in range(1, 5)]].astype(float).values
        typ = U.loc[pep, 'peptidetype']; sgn = -1 if typ == 'full' else 1
        rec.append(dict(temperature_C=T, peptide=pep, peptidetype=typ,
                        **{f'raw_r{i+1}': raw[i] for i in range(4)}, **{f'pk_access_r{i+1}': sgn * raw[i] for i in range(4)},
                        raw_mean=raw.mean(), pk_access_mean=sgn * raw.mean(),
                        adj_p=U.loc[pep, f'adj_p-val_comparedby_wt_{T}_pk_ts_{T}'],
                        direction='more PK accessible' if sgn * raw.mean() > 0 else 'less PK accessible'))
    pd.DataFrame(rec).to_csv(out, index=False)

STYLE = {'svg.fonttype': 'none', 'pdf.fonttype': 42, 'font.family': 'Arial', 'savefig.transparent': False,
         'mathtext.fontset': 'custom', 'mathtext.rm': 'Arial', 'mathtext.it': 'Arial:italic'}
W, H, Y0 = 165.0, 160.0, 140.0             # canvas in pt; Y0 = y of the canvas top on the figure page
X_CELL, CW, XR = 143.5, 3.62, 142.4        # first cell x, cell width, right edge of peptide labels
ROW_Y = {0: 158.3, **{k: 174.6 + (k - 1) * 7.91 for k in range(1, 9)}}
RH = 7.93

def main(data='Fig5C_myosin_replicates.csv', stem='Fig5C_PK_direction'):
    mpl.rcdefaults(); mpl.rcParams.update(STYLE)
    df = pd.read_csv(data).set_index(['temperature_C', 'peptide'])
    fig = plt.figure(figsize=(W / 72, H / 72)); fig.patch.set_facecolor('white')
    fx = lambda x: x / W
    fy = lambda y: 1 - (y - Y0) / H
    from matplotlib.textpath import TextToPath
    from matplotlib.font_manager import FontProperties
    t2p = TextToPath()
    def width_pt(t):   # exact advance width from font outlines (dpi-independent)
        fp = FontProperties(family='Arial', weight=t.get_fontweight(), size=t.get_fontsize())
        return t2p.get_text_width_height_descent(t.get_text(), fp, ismath=False)[0]
    def text(x, y, s, **kw):
        return fig.text(fx(x), fy(y), s, **kw)
    def vbar(x, y0, y1):
        fig.add_artist(plt.Line2D([fx(x)] * 2, [fy(y0), fy(y1)], color='#231F20', lw=0.7, solid_capstyle='butt'))

    text((58.6 + 153.3) / 2, 143.7, 'Myosin peptide sequences', fontsize=8, color=INK, ha='center', va='top')
    norm = Normalize(-VMAX, VMAX)
    for k, (T, pep, left, sup, right, semi) in enumerate(ROWS):
        y = ROW_Y[k]; yc = y + RH / 2; base = yc + 2.15
        vals = df.loc[(T, pep), [f'pk_access_r{i}' for i in range(1, 5)]].values
        for i, v in enumerate(vals):
            fig.add_artist(Rectangle((fx(X_CELL + i * CW), fy(y + RH)), CW / W, RH / H, transform=fig.transFigure,
                                     facecolor=CMAP(norm(v)), edgecolor=CMAP(norm(v)), lw=0.15))
        kw = dict(fontsize=6, color=INK if semi else TXT, fontweight='bold' if semi else 'normal', va='baseline')
        x = XR
        if right:
            t = text(x, base, right, ha='right', **kw); x -= width_pt(t)
        if sup:
            t = text(x, base - 1.7, sup, ha='right', **{**kw, 'fontsize': 3.5}); x -= width_pt(t)
        text(x, base, left, ha='right', **kw)
    # group labels and brackets (positions on the figure page)
    text(35.7, 161.0, '15°C', fontsize=6.4, fontweight='bold', color=TCOL[15], ha='left', va='center')
    text(75.5, 157.5, 'Motor', fontsize=6.4, color=INK, ha='right', va='center')
    text(75.5, 165.2, 'domain', fontsize=6.4, color=INK, ha='right', va='center')
    vbar(82.3, 157.6, 166.8)
    text(23.6, 191.0, '25°C', fontsize=6.4, fontweight='bold', color=TCOL[25], ha='left', va='center')
    text(39.5, 201.2, 'Motor', fontsize=6.4, color=INK, ha='right', va='center')
    text(39.5, 208.9, 'domain', fontsize=6.4, color=INK, ha='right', va='center')
    vbar(42.4, 176.6, 220.1)
    text(39.6, 228.2, 'Tail', fontsize=6.4, color=INK, ha='right', va='center')
    vbar(42.4, 222.3, 236.8)
    text(141.6, 242.0, 'Biological replicate', fontsize=5.84, color=GREY, ha='right', va='center')
    for i in range(4):
        text(X_CELL + (i + 0.5) * CW, 242.0, str(i + 1), fontsize=5.84, color=GREY, ha='center', va='center')
    # colour bar with direction key
    cx0, cx1, cy0, cy1 = 88.1, 143.6, 258.3, 261.9
    text((cx0 + cx1) / 2, 250.1, 'PK accessibility', fontsize=5.6, color=TXT, ha='center', va='top')
    cax = fig.add_axes([fx(cx0), fy(cy1), (cx1 - cx0) / W, (cy1 - cy0) / H])
    cax.imshow(np.linspace(-VMAX, VMAX, 512)[None, :], aspect='auto', cmap=CMAP, norm=norm, extent=(-VMAX, VMAX, 0, 1))
    cax.set_axis_off()
    for v in range(-VMAX, VMAX + 1):
        xv = cx0 + (v + VMAX) / (2 * VMAX) * (cx1 - cx0)
        fig.add_artist(plt.Line2D([fx(xv)] * 2, [fy(cy1), fy(cy1 + 1.8)], color='#231F20', lw=0.6))
        text(xv, 266.5, str(v).replace('-', '\u2212'), fontsize=4.8, color=TXT, ha='center', va='top')
    text((cx0 + cx1) / 2, 272.1, 'Log$_2$ ($\\it{myosin}$-$\\it{ts}$/WT)', fontsize=5.6, color=TXT, ha='center', va='top')
    ya = 281.5; mid = (cx0 + cx1) / 2
    for x_from, x_to, col in [(mid - 2.5, cx0, BLUE), (mid + 2.5, cx1, RED)]:
        fig.add_artist(FancyArrowPatch((fx(x_from), fy(ya)), (fx(x_to), fy(ya)), transform=fig.transFigure,
                                       arrowstyle='-|>,head_length=2.2,head_width=1.1', lw=0.6, color=col,
                                       shrinkA=0, shrinkB=0))
    for xc, word, col in [((cx0 + mid) / 2, 'Less in', BLUE), ((mid + cx1) / 2, 'More in', RED)]:
        text(xc, 283.6, word, fontsize=5.6, color=col, ha='center', va='top')
        text(xc, 289.8, 'myosin-ts', fontsize=5.6, color=col, fontstyle='italic', ha='center', va='top')
    fig.savefig(stem + '.svg'); fig.savefig(stem + '.pdf'); fig.savefig(stem + '.png', dpi=600)
    return fig

if __name__ == '__main__':
    if '--rebuild' in sys.argv:
        build_data()
    main()
