
import sys, json, os, subprocess, time
sys.argv=['x']
exec(open('run_pn_notebooks.py').read().split("if __name__")[0])
from pathlib import Path
GAF = '<WORK_DIR>/pnrun/goa_worm.gaf.gz'
RES = "celegans_pn_working_ver_with_symbols_20250331.csv"
RES_OLD = "celegans_pn_working_ver_with_symbols_20250331_backup_2026-09-23.csv"
subs_rows = json.load(open('extra_subs_PNrows.json'))
def run_abs(nb_path, tag, extra):
    name = Path(nb_path).stem + '__' + tag
    outdir = (Path('nb_runs_final') / name).resolve(); outdir.mkdir(parents=True, exist_ok=True)
    global EXTRA_SUBS
    nb = nbformat.read(nb_path, as_version=4)
    raw = '\n'.join(c.source.replace(OLD_PREFIX, NEW_PREFIX) for c in nb.cells if c.cell_type=='code')
    applied = {a[:40]: raw.count(a) for a in extra}
    EXTRA_SUBS = extra                      # applied by to_script BEFORE indentation (tag 'new')
    src = to_script(nb_path, 'new', str(outdir))
    (outdir/'script.py').write_text(src)
    p = subprocess.run([sys.executable, 'script.py'], capture_output=True, text=True, cwd=str(outdir), timeout=1800)
    (outdir/'stdout.log').write_text(p.stdout); (outdir/'stderr.log').write_text(p.stderr)
    errs=[l for l in p.stdout.splitlines() if 'ERROR]' in l]
    return dict(nb=name, rc=p.returncode, n_err=len(errs), errs=errs[:5], applied=applied, outdir=str(outdir))
NB1 = SCRIPTS + "Fig 4/pellet_impute_wtd9_r2/20260720_GO_analysis_aging_impute_wtd2pellet_PK_WCL_solubility_add_pn.ipynb"
NB4 = '<WORK_DIR>/pnrun/20260720_Fig4E_Q40_GO_PMP_PNremoved.ipynb'
res=[]
for nb in [NB1, NB4]:
    for tag in ['new']:
        extra = {"'/tmp/goa_worm.gaf.gz'": repr(GAF)}
        if tag=='old': extra[RES] = RES_OLD
        else:
            extra.update(subs_rows)
            if 'Fig4E' in nb: extra['pn_uni=set()'] = "import re as _re\nfor _k in list(_sym2uni):\n    _m = _re.match(r'^(\\d+)-(Mar|Jun|Sep)$', _k)\n    if _m:\n        _sym2uni[{'Mar':'marc','Jun':'jun','Sep':'sept'}[_m.group(2)] + '-' + _m.group(1)] |= _sym2uni[_k]   # SimpleMine has Excel-mangled names\npn_uni=set()"
            extra["plt.savefig(data_folder/'pn_go_final_grouped_PNremoved_20260720.svg')"] = "plt.savefig('Fig1F_PN_GO_bar_PNpatched_10-16-26.svg', bbox_inches='tight', pad_inches=0.02); plt.savefig('Fig1F_PN_GO_bar_PNpatched_10-16-26.png', dpi=300, bbox_inches='tight', pad_inches=0.02)"
            extra["plt.savefig(data_folder/'analyzed/pn_go_final_grouped_PNremoved_q40.svg')"] = "plt.savefig('Fig4F_PN_GO_bar_PNpatched_10-16-26.svg', bbox_inches='tight', pad_inches=0.02); plt.savefig('Fig4F_PN_GO_bar_PNpatched_10-16-26.png', dpi=300, bbox_inches='tight', pad_inches=0.02)"
            extra["plt.rcParams['svg.fonttype'] = 'none'"] = "plt.rcParams['svg.fonttype'] = 'none'\nplt.rcParams.update({'mathtext.fontset':'custom','mathtext.rm':'Arial','mathtext.it':'Arial:italic','mathtext.bf':'Arial:bold','mathtext.sf':'Arial'})"
        r = run_abs(nb, tag, extra); print(json.dumps(r), flush=True); res.append(r)
json.dump(res, open('final_runs_summary.json','w'), indent=1)
