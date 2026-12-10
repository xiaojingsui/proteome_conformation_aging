"""Fig 6B (GO version): PANTHER over-representation of GO terms for the PN members of each Fig 6A cluster,
tested against the 4,179 proteins quantified in all three datasets (same foreground/background as the PN-group panel).

Runs full GO (CC, BP, MF) and PANTHER GO-Slim (CC, BP, MF); Fisher's exact test, PANTHER FDR. Only over-represented ('+') terms
are kept. Results are cached per (cluster, annotation) in <OUT>/go_cache/ so re-runs do not re-query the server.

Outputs: <OUT>/Fig6B_GO_panther_PNmembers_vs_proteome.csv   (all terms, all clusters; columns: cluster, n_cluster, annot, onto, slim, go_id, term, n_list, n_ref, expected, fold, p, fdr)
Usage  : python fetch_fig6B_go_panther.py [OUT_DIR]
"""
import os, sys, json, time
import numpy as np, pandas as pd, requests
import matplotlib as mpl
mpl.use('Agg')

SRC = os.path.dirname(os.path.abspath(__file__))
OUT = sys.argv[1] if len(sys.argv) > 1 else os.getcwd()
CACHE = os.path.join(OUT, 'go_cache'); os.makedirs(CACHE, exist_ok=True)

def apply_figure_style(*a, **k): pass                            # build_fig6_heatmaps.py expects it; no plotting here
PHYSCHEM_PALETTE = {"annotation_pk_day6": "lightblue", "annotation_pk_day9": "#4682b4", "annotation_pk_q35": "#90ee90",
                    "annotation_pk_q40": "#228B22", "annotation_pk_myo_ts_15": "#cdb4db", "annotation_pk_myo_ts_25": "#9d4edd"}
exec(open(os.path.join(SRC, 'build_fig6_data.py')).read())       # load_peptides, build_protein_table, annotate, D
exec(open(os.path.join(SRC, 'build_fig6_heatmaps.py')).read())   # SPEC_ORDER, spec_class, ...

common = load_peptides()
prot, pep = build_protein_table(common)
prot = annotate(prot)
prot['spec'] = prot.apply(spec_class, axis=1)
acc_of = lambda idx: idx.to_series().str.split('|').str[1]
prot['acc'] = acc_of(prot.index)

bg_ids = sorted(common['proteinid_common'].unique())
ref_accs = sorted(set(pd.Index(bg_ids).to_series().str.split('|').str[1].dropna()))
ref = ','.join(ref_accs)
print(f'background: {len(bg_ids)} proteins, {len(ref_accs)} accessions')

ANNOTS = [('GO:0005575', 'CC', False), ('GO:0008150', 'BP', False), ('GO:0003674', 'MF', False),
          ('ANNOT_TYPE_ID_PANTHER_GO_SLIM_CC', 'CC', True), ('ANNOT_TYPE_ID_PANTHER_GO_SLIM_BP', 'BP', True),
          ('ANNOT_TYPE_ID_PANTHER_GO_SLIM_MF', 'MF', True)]

def panther(accs, annot):
    r = requests.post('https://pantherdb.org/services/oai/pantherdb/enrich/overrep',
                      data={'geneInputList': ','.join(accs), 'organism': '6239', 'refInputList': ref, 'refOrganism': '6239',
                            'annotDataSet': annot, 'enrichmentTestType': 'FISHER', 'correction': 'FDR'}, timeout=300)
    r.raise_for_status()
    return r.json()

def parse(j):
    res = j['results']['result']; res = res if isinstance(res, list) else [res]
    rows = []
    for x in res:
        t = x.get('term', {})
        rows.append(dict(go_id=t.get('id'), term=t.get('label'), n_list=x.get('number_in_list'), n_ref=x.get('number_in_reference'),
                         expected=x.get('expected'), fold=x.get('fold_enrichment'), p=x.get('pValue'), fdr=x.get('fdr'), direction=x.get('plus_minus')))
    return pd.DataFrame(rows)

pnp = prot[prot['branch'] != 'non-pn']
out = []
for s in SPEC_ORDER:
    accs = sorted(pnp.loc[pnp['spec'] == s, 'acc'].dropna().unique())
    for annot, onto, slim in ANNOTS:
        fn = os.path.join(CACHE, f"{s.replace(' ', '_').replace('+', 'and')}__{annot.replace(':', '_')}.json")
        if os.path.exists(fn):
            j = json.load(open(fn))
        else:
            j, err = None, None
            for k in range(3):
                try: j = panther(accs, annot); break
                except Exception as e: err = e; time.sleep(15)
            if j is None: print(s, annot, 'FAILED', str(err)[:100]); continue
            json.dump(j, open(fn, 'w'))
            time.sleep(1)
        d = parse(j)
        d = d[d['direction'] == '+'].drop(columns='direction')
        d.insert(0, 'slim', slim); d.insert(0, 'onto', onto); d.insert(0, 'annot', annot)
        d.insert(0, 'n_cluster', len(accs)); d.insert(0, 'cluster', s)
        out.append(d)
        print(f'{s:20s} {annot:34s} n={len(accs):3d}  terms(+)={len(d):5d}  FDR<0.05: {(d.fdr < 0.05).sum()}')
go = pd.concat(out, ignore_index=True)
go.to_csv(os.path.join(OUT, 'Fig6B_GO_panther_PNmembers_vs_proteome.csv'), index=False)
print('saved', os.path.join(OUT, 'Fig6B_GO_panther_PNmembers_vs_proteome.csv'), go.shape)
