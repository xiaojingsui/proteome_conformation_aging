
"""Execute analysis notebooks as plain scripts (no Jupyter kernel): data paths are rewritten from OLD_PREFIX to
NEW_PREFIX, the PN list file is selected by tag ('old' = previous list, 'new' = current list) and savefig targets are
redirected into ./nb_runs/<tag>/<nb>/. Each cell is wrapped in try/except so one failing cell does not abort the run;
stdout of every cell is captured."""
import json, re, sys, os, time, subprocess
from pathlib import Path
import nbformat
OLD_PREFIX = '/Users/xiaojingsui/OneDrive - Northwestern University/'
NEW_PREFIX = '/Users/xiaojingsui/Library/CloudStorage/OneDrive-NorthwesternUniversity/'
PN_FILES = {'old': 'working_ver_with_symbols_backup_2026-09-23_pre-sHSP-DnaJ.csv', 'new': 'working_ver_with_symbols.csv'}
SCRIPTS = NEW_PREFIX + 'Python scripts/manuscript/'
HEADER = """
import sys, os, traceback
from pathlib import Path
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd
pd.set_option('display.width', 200); pd.set_option('display.max_columns', 30)
OUTDIR = Path(r'%s')
def display(*a, **k):
    for x in a:
        try: print(x.head(5).to_string() if hasattr(x, 'head') else str(x)[:500])
        except Exception: print(str(x)[:500])
def get_ipython(): return None
_orig_savefig = plt.savefig
def _savefig(fname, *a, **k):
    return _orig_savefig(str(OUTDIR / Path(str(fname)).name), *a, **k)
plt.savefig = _savefig
"""
EXTRA_SUBS = json.load(open(os.environ['EXTRA_SUBS'])) if os.environ.get('EXTRA_SUBS') else {}
def to_script(nb_path, tag, outdir):
    nb = nbformat.read(nb_path, as_version=4)
    parts = [HEADER % outdir]
    for i, c in enumerate(nb.cells):
        if c.cell_type != 'code': continue
        s = c.source.replace(OLD_PREFIX, NEW_PREFIX)
        s = s.replace("'working_ver_with_symbols.csv'", "'%s'" % PN_FILES[tag]).replace('"working_ver_with_symbols.csv"', '"%s"' % PN_FILES[tag])
        if tag == 'new':
            for a, b in EXTRA_SUBS.items(): s = s.replace(a, b)
        s = '\n'.join(l for l in s.splitlines() if not l.lstrip().startswith(('%', '!')))
        # fig.savefig(...) on Figure objects -> route through the patched plt.savefig via a wrapper
        s = re.sub(r'(\w+)\.savefig\(', lambda m: 'plt.savefig(' if m.group(1) != 'plt' else 'plt.savefig(', s)
        body = '\n'.join('    ' + l for l in s.splitlines())
        body = body + '\n    pass'   # comment-only or empty cells
        parts.append("print('[cell %d]')\ntry:\n%s\nexcept Exception as e:\n    print('[cell %d ERROR]', type(e).__name__, str(e)[:300]); traceback.print_exc(limit=1)" % (i, body, i))
    return '\n\n'.join(parts)
def run(nb_rel, tag, timeout=3600):
    name = Path(nb_rel).stem
    outdir = (Path('nb_runs') / tag / name).resolve(); outdir.mkdir(parents=True, exist_ok=True)
    script = outdir / (name + '.py'); script.write_text(to_script(SCRIPTS + nb_rel, tag, outdir))
    t0 = time.time()
    p = subprocess.run([sys.executable, str(script)], capture_output=True, text=True, timeout=timeout, cwd=str(outdir))
    (outdir / 'stdout.log').write_text(p.stdout); (outdir / 'stderr.log').write_text(p.stderr)
    errs = [l for l in p.stdout.splitlines() if 'ERROR]' in l]
    return dict(notebook=name, tag=tag, seconds=round(time.time() - t0), rc=p.returncode, n_errors=len(errs), errors=errs[:6], outdir=str(outdir))
if __name__ == '__main__':
    tags = sys.argv[1].split(','); nbs = sys.argv[2:]; results = []
    for nb in nbs:
        for tag in tags:
            r = run(nb, tag); print(json.dumps(r), flush=True); results.append(r)
    json.dump(results, open('nb_runs/summary_%d.json' % int(time.time()), 'w'), indent=1)
