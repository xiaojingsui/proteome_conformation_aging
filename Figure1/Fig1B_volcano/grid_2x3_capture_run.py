import sys, os, json
os.environ['EXTRA_SUBS'] = os.path.abspath('extra_subs_noalpha_raster.json')
sys.path.insert(0, '.')
import run_pn_notebooks as R
CAP = '''
import seaborn as _sns, numpy as _np, pickle as _pk
_CAP = []; _ALL = {}
_orig_sc = _sns.scatterplot
def _sc(*a, **k):
    try:
        d = k.get('data'); x = k.get('x'); y = k.get('y')
        xs = _np.asarray(d[x]) if isinstance(x, str) else _np.asarray(x)
        ys = _np.asarray(d[y]) if isinstance(y, str) else _np.asarray(y)
        _CAP.append(dict(color=k.get('color'), label=k.get('label'), x=xs, y=ys, s=k.get('s')))
    except Exception as e:
        print('[capture skip]', e)
    return _orig_sc(*a, **k)
_sns.scatterplot = _sc
_orig_subplots = plt.subplots
def _subplots(*a, **k):
    _CAP.clear(); return _orig_subplots(*a, **k)
plt.subplots = _subplots
_prev_savefig = plt.savefig
def _savefig2(fname, *a, **k):
    _ALL[Path(str(fname)).name] = list(_CAP)
    _pk.dump(_ALL, open(OUTDIR / 'captured_layers.pkl', 'wb'))
    return _prev_savefig(fname, *a, **k)
plt.savefig = _savefig2
'''
R.HEADER = R.HEADER + CAP
r = R.run("Fig 4/pellet_impute_wtd9_r2/20260324_polyQ_aging_Python_pel_wt_d9_impute_Limma_D169-PK_solubilityCombined_WCL_volcano_plots_PN.ipynb", 'new')
print(json.dumps(r))
