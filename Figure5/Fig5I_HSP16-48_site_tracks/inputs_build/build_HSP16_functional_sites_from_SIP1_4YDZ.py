"""
Fig 5I input builder - functional-site residues derived from SIP-1 (PDB 4YDZ) alone and transferred to HSP-16.48 by alignment.
Paths of the form <INPUT_DIR>/... refer to the input files of this step (structure files downloaded
from the RCSB PDB and outputs of the preceding steps; see the README of this figure folder).
"""
import json
import re
import os
import numpy as np
import pandas as pd
import requests
from pathlib import Path
from Bio.PDB import MMCIFParser, NeighborSearch
from Bio import Align
from Bio.Align import substitution_matrices
from collections import defaultdict, Counter

# ---- Load aging dataset
ns_age = {}
exec(open('/Users/xiaojingsui/Library/CloudStorage/OneDrive-NorthwesternUniversity/Python scripts/manuscript/Fig 4/pellet_impute_wtd9_r2/fig2_structures_3comparisons_20260923/sui_pk_preamble.py').read(), ns_age)
dfA = ns_age['df_final']
gA = dfA.genesymbol_clean.fillna('').astype(str)

# ---- Load myosin-ts dataset
nb = json.load(open('/Users/xiaojingsui/Library/CloudStorage/OneDrive-NorthwesternUniversity/Python scripts/manuscript/Fig 2/20250519_myosin_ts_limma_PK_POI_real_longevity.ipynb'))
code = [''.join(c['source']) for c in nb['cells'] if c['cell_type'] == 'code']
ns_my = {'display': lambda *a, **k: None}
for i in range(26):
    s = code[i]
    if s.lstrip().startswith('#export'):
        continue
    s = s.replace("/Users/xiaojingsui/OneDrive - Northwestern University/",
                  "/Users/xiaojingsui/Library/CloudStorage/OneDrive-NorthwesternUniversity/")
    s = s.replace("df.columns.str.replace(replace_str,'')",
                  "df.columns.str.replace(replace_str,'',regex=True)")
    s = re.sub(r"^\s*display\(.*\)\s*$", "", s, flags=re.M)
    s = re.sub(r"^\s*print\(.*\)\s*$", "", s, flags=re.M)
    try:
        exec(s, ns_my)
    except Exception as e:
        print('cell', i, 'ERR', type(e).__name__, str(e)[:300])
        break
dfM = ns_my.get('df_final_0')
gM = dfM.genesymbol_clean.fillna('').astype(str)

# ---- Filter to sHSP genes
pat = r'^(hsp-16\.|hsp-12\.|hsp-17|hsp-25|hsp-43|sip-1|hsp-20|F08H9\.4|Y55F3BR\.6|T27E4|C14F11\.5)'
A = dfA[gA.str.match(pat, case=False) & dfA.peptidesequence.notna()]
Mm = dfM[gM.str.match(pat, case=False) & dfM.peptidesequence.notna()]

# ---- Build peptide tables
def peptab(d, tags, idcol):
    semi = d.peptidetype.astype(str).str.lower().str.contains('half|semi')
    t = pd.DataFrame({'gene': d.genesymbol_clean.values, 'protein_id': d[idcol].values,
                      'peptide': d.peptidesequence.values,
                      'ptype': np.where(semi, 'semi', 'full'),
                      'start': d.startposition.astype(int).values,
                      'end': d.endposition.astype(int).values})
    for tag, (c, s) in tags.items():
        fc = d[f'corrected_avg_log2_fc_comparedby{c}_pk{s}'].values
        p = d[f'adj_p-val_comparedby{c}_pk{s}'].values
        t[f'log2_{tag}'] = fc
        t[f'adjp_{tag}'] = p
        t[f'prot_{tag}'] = np.where(t.ptype == 'semi', -fc, fc)
        t[f'sig_{tag}'] = (p <= 0.05) & (np.abs(fc) >= 1)
    return t.sort_values(['gene', 'start']).reset_index(drop=True)

TA = {'wtd6_vs_wtd1': ('_wt_d1', '_wt_d6'), 'wtd9_vs_wtd1': ('_wt_d1', '_wt_d9'),
      'q35d9_vs_wtd1': ('_wt_d1', '_polyq_d9'), 'q35d1_vs_wtd1': ('_wt_d1', '_polyq_d1')}
TM = {'ts15_vs_wt15': ('_wt_15', '_ts_15'), 'ts25_vs_wt25': ('_wt_25', '_ts_25'),
      'wt25_vs_wt15': ('_wt_15', '_wt_25')}
PA = peptab(A, TA, 'protein id')
PM = peptab(Mm, TM, 'proteinid')
PMc = PM[~PM.peptide.str.contains(r'\*')]

# ---- Fetch UniProt sequences
accs = {'hsp-16.1/16.11': 'P34696', 'hsp-16.2': 'P06582', 'hsp-16.41': 'P06581',
        'hsp-16.48/16.49': 'P02513', 'sip-1': 'Q20363'}
U = {}
for g, a in accs.items():
    r = requests.get(f'https://rest.uniprot.org/uniprotkb/{a}.json', timeout=30)
    r.raise_for_status()
    j = r.json()
    seq = j['sequence']['value']
    U[g] = dict(acc=a, seq=seq, len=len(seq), feats=j.get('features', []),
                xrefs=j.get('uniProtKBCrossReferences', []))

seqS = U['sip-1']['seq']

# ---- Load PDB assembly and compute contacts
os.makedirs('pdb', exist_ok=True)
import shutil
shutil.copy('<INPUT_DIR>/4YDZ-assembly1.cif', 'pdb/4YDZ-assembly1.cif')
sa = MMCIFParser(QUIET=True).get_structure('asm', 'pdb/4YDZ-assembly1.cif')
ma = sa[0]

atoms = [a for a in ma.get_atoms() if a.element != 'H']
ns = NeighborSearch(atoms)
pairs = ns.search_all(4.0, 'R')

cont = defaultdict(lambda: defaultdict(set))

def seg(n):
    if n <= 45: return 'NTR'
    if n >= 128: return 'CTR'
    if 87 <= n <= 100: return 'b67'
    return 'ACD'

for r1, r2 in pairs:
    c1, c2 = r1.get_parent().id, r2.get_parent().id
    if c1 == c2: continue
    n1, n2 = r1.id[1], r2.id[1]
    cont[(c1, n1)][seg(n2)].add(c2)
    cont[(c2, n2)][seg(n1)].add(c1)

nchain_with = Counter()
hit = defaultdict(Counter)
for c in ma:
    for x in c:
        if x.id[0] != ' ': continue
        nchain_with[x.id[1]] += 1
        for k in cont.get((c.id, x.id[1]), {}):
            hit[k][x.id[1]] += 1

tab = pd.DataFrame({k: pd.Series(hit[k]) for k in ['NTR', 'CTR', 'b67', 'ACD']}).fillna(0).astype(int)
tab['n'] = pd.Series(nchain_with)
tab = tab.sort_index()
tab['aa'] = [seqS[i - 1] for i in tab.index]
for k in ['NTR', 'CTR', 'b67', 'ACD']:
    tab[k + '_f'] = (tab[k] / tab['n']).round(2)

# ---- Define SIP-1 sites and strands
SIP_SITES = {
    'β4/β8 groove (IXI pocket)': [64, 67, 68, 69, 70, 71, 72, 73, 107, 110, 111, 112, 113, 114, 115, 116],
    'β6+7 dimer interface': [86, 88, 89, 90, 91, 92, 93, 94, 95, 96, 97, 98, 100],
    'NTR groove plug (FNNIV)': [32, 33, 34, 35, 36, 38, 39, 40, 41],
    'C-term IXI motif': [132, 133, 134, 135, 136, 137, 138, 139, 140, 141],
}
SIP_STRANDS = [('β2', 46, 48), ('β3', 50, 58), ('β4', 67, 72), ('β5', 75, 85),
               ('β6+7', 87, 100), ('β8', 111, 114), ('β9', 118, 126)]

# ---- Align sequences to SIP-1
al = Align.PairwiseAligner()
al.substitution_matrix = substitution_matrices.load('BLOSUM62')
al.open_gap_score = -10
al.extend_gap_score = -0.5
al.mode = 'global'
MAPS = {}
for g in ['hsp-16.1/16.11', 'hsp-16.2', 'hsp-16.41', 'hsp-16.48/16.49']:
    a = al.align(seqS, U[g]['seq'])[0]
    mp = {}
    for (s0, s1), (t0, t1) in zip(*a.aligned):
        for k in range(s1 - s0):
            mp[s0 + k + 1] = t0 + k + 1
    MAPS[g] = mp

# ---- Build track/domain/length defs
GENES = {'hsp-16.1': 'hsp-16.1/16.11', 'hsp-16.48': 'hsp-16.48/16.49',
         'hsp-16.2': 'hsp-16.2', 'hsp-16.41': 'hsp-16.41'}

def tsites(g):
    mp = MAPS[GENES[g]]
    L = U[GENES[g]]['len']
    f = lambda ks: [int(mp[k]) for k in ks if k in mp]
    trk = [('β4/β8 IXI pocket', f(SIP_SITES['β4/β8 groove (IXI pocket)'])),
           ('β6+7 dimer interface', f(SIP_SITES['β6+7 dimer interface'])),
           ('C-term IXI motif', f(SIP_SITES['C-term IXI motif']))]
    b2 = int(mp[46])
    b9 = int(mp[126])
    dom = [('NTR', 1, b2 - 1, '#d9d9d9'), ('ACD', b2, b9, '#8c8c8c'), ('CTR', b9 + 1, L, '#d9d9d9')]
    return trk, dom, L

TRK, DOM, LEN = {}, {}, {}
for g in GENES:
    TRK[g], DOM[g], LEN[g] = tsites(g)

# ---- Write functional sites CSV
rows = []
for g in GENES:
    mp = MAPS[GENES[g]]
    inv = {v: k for k, v in mp.items()}
    for lab, res in TRK[g]:
        for r in res:
            rows.append(dict(gene=g, uniprot=U[GENES[g]]['acc'], track=lab, residue=r,
                             aa=U[GENES[g]]['seq'][r - 1], sip1_residue=inv[r],
                             sip1_aa=seqS[inv[r] - 1]))
    for n, s, e in SIP_STRANDS:
        rows.append(dict(gene=g, uniprot=U[GENES[g]]['acc'], track=f'strand {n}',
                         residue=f'{int(mp[s])}-{int(mp[e])}', aa='', sip1_residue=f'{s}-{e}', sip1_aa=''))
    for lab, a, b, _ in DOM[g]:
        rows.append(dict(gene=g, uniprot=U[GENES[g]]['acc'], track=f'region {lab}',
                         residue=f'{a}-{b}', aa='', sip1_residue='', sip1_aa=''))

SITES = pd.DataFrame(rows)
SITES.to_csv('HSP16_functional_sites_from_SIP1_4YDZ.csv', index=False)