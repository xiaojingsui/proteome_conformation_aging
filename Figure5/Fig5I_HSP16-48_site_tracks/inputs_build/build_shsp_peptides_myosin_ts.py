"""
Fig 5I input builder - sHSP peptide table (myosin-ts vs WT, 15 C and 25 C) extracted from the myosin-ts limma pipeline (cells 0-25 of Fig 2/20250519_myosin_ts_limma_PK_POI_real_longevity.ipynb).
Paths of the form <INPUT_DIR>/... refer to the input files of this step (structure files downloaded
from the RCSB PDB and outputs of the preceding steps; see the README of this figure folder).
"""
import json, re, pandas as pd, numpy as np, os
from pathlib import Path

nb = json.load(open("/Users/xiaojingsui/Library/CloudStorage/OneDrive-NorthwesternUniversity/Python scripts/manuscript/Fig 2/20250519_myosin_ts_limma_PK_POI_real_longevity.ipynb"))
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

pat = r'^(hsp-16\.|hsp-12\.|hsp-17|hsp-25|hsp-43|sip-1|hsp-20|F08H9\.4|Y55F3BR\.6|T27E4|C14F11\.5)'
gM = dfM.genesymbol_clean.fillna('').astype(str)
Mm = dfM[gM.str.match(pat, case=False) & dfM.peptidesequence.notna()]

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

TM = {'ts15_vs_wt15': ('_wt_15', '_ts_15'), 'ts25_vs_wt25': ('_wt_25', '_ts_25'),
      'wt25_vs_wt15': ('_wt_15', '_wt_25')}
PM = peptab(Mm, TM, 'proteinid')
PM.to_csv('shsp_peptides_myosin_ts.csv', index=False)