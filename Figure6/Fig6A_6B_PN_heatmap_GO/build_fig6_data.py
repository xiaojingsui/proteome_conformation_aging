"""Fig 6 data layer: peptide tables -> protein-level |log2FC| of significant peptides, 7 conditions.
polyQ contrasts are vs WT (N2 20 C d1): Q24, Q35, Q40. Produces `prot`."""
import pandas as pd, numpy as np
from pathlib import Path

D = Path('/Users/xiaojingsui/Library/CloudStorage/OneDrive-NorthwesternUniversity/Postdoc_Northwestern/Collaborate with Miguel')
A = D / 'summary/comparison_heatmap/all'

CONDS = {  # tag: (control token, sample token)
    'wt_d6': ('_wt_d1', '_wt_d6'), 'wt_d9': ('_wt_d1', '_wt_d9'),
    'q24': ('_n2_20c_d1', '_q24_d1'), 'q35': ('_n2_20c_d1', '_q35_d1'), 'q40': ('_n2_20c_d1', '_q40_d1'),
    'ts_15': ('_wt_15', '_ts_15'), 'ts_25': ('_wt_25', '_ts_25')}
FC = {t: f'corrected_avg_log2_fc_comparedby{c}_pk{s}' for t, (c, s) in CONDS.items()}
PV = {t: f'adj_p-val_comparedby{c}_pk{s}' for t, (c, s) in CONDS.items()}
THR, PTHR = np.log2(2), 0.05

def load_peptides():
    df_3 = pd.read_excel(A / 'WT_aging_pk_peptide.xlsx').drop_duplicates(subset=['peptidesequence'])
    df_2 = pd.read_excel(A / 'paramyosin_Q_HS_ts_pk_peptide.xlsx').drop_duplicates(subset=['peptidesequence'])  # vs WT
    df_1 = pd.read_excel(A / 'myosin_ts_pk_peptide.xlsx').drop_duplicates(subset=['peptidesequence'])
    r = df_1.merge(df_2, on='peptidesequence', how='outer').merge(df_3, on='peptidesequence', how='outer')
    ids = set(r['protein id_x'].dropna()) & set(r['protein id_y'].dropna()) & set(r['protein id'].dropna())
    def common_id(row):
        for col in ['protein id_x', 'protein id_y', 'protein id']:
            if row[col] in ids: return row[col]
        return np.nan
    r['proteinid_common'] = r.apply(common_id, axis=1)
    return r.dropna(subset=['proteinid_common'])

def cond_abs_median(s):
    v = s.dropna().abs()
    if v.empty: return np.nan
    f = v[v >= 1]
    return np.nanmedian(f if len(f) else v)

def build_protein_table(common):
    sig = {t: ((common[PV[t]] <= PTHR) & (common[FC[t]].abs() >= THR)).fillna(False) for t in CONDS}
    any_sig = np.logical_or.reduce([m.values for m in sig.values()])
    pep = common[any_sig].copy()
    for t in CONDS: pep['sig_' + t] = sig[t][any_sig].values
    prot = pep.groupby('proteinid_common')[[FC[t] for t in CONDS]].agg(cond_abs_median)
    prot.columns = list(CONDS)
    flags = pep.groupby('proteinid_common')[['sig_' + t for t in CONDS]].any()
    flags.columns = ['sig_in_' + t for t in CONDS]
    return prot.join(flags), pep

def annotate(prot):
    gmap = pd.read_csv(D / 'summary/comparison/unc15_polyQ_hs_pk_proteinid_genename_chaperome.csv',
                       usecols=['proteinid', 'genesymbol_clean', 'Family (Interpro-match)'], low_memory=False
                       ).drop_duplicates('proteinid').set_index('proteinid')
    prot['genesymbol_clean'] = prot.index.map(gmap['genesymbol_clean'])
    prot['chaperone_family'] = prot.index.map(gmap['Family (Interpro-match)'])
    fallback = prot.index.to_series().str.split('|').str[2].str.replace('_CAEEL', '', regex=False).str.lower()
    prot['genesymbol_clean'] = prot['genesymbol_clean'].fillna(fallback)
    pn = pd.read_csv(D / 'summary/celegans_pn/working_ver_with_symbols.csv').drop_duplicates('symbol_ncbi').set_index('symbol_ncbi')
    prot['branch'] = prot['genesymbol_clean'].map(pn['branch']).fillna('non-pn')
    return prot
