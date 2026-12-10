# Hallmark x condition enrichment with (i) hypergeometric, (ii) peptide-count/abundance-matched permutation, (iii) logistic regression
import pandas as pd, numpy as np, json
from scipy.stats import hypergeom
from statsmodels.stats.multitest import multipletests
import statsmodels.api as sm
rng = np.random.default_rng(0)

PROT = pd.read_parquet('sets/protein_layers.parquet')
hall = {h:set(g) for h,g in json.load(open('hallmarks/hallmark_genes_WB.json')).items()}
sym2wb = json.load(open('hallmarks/symbol_to_wb.json'))
pn_symbols = set(pd.read_csv("/Users/xiaojingsui/Library/CloudStorage/OneDrive-NorthwesternUniversity/Postdoc_Northwestern/Collaborate with Miguel/summary/resource/celegans_pn_working_ver_with_symbols_20250331.csv")['symbol_ncbi'].dropna().astype(str).str.strip())
ts3 = pd.read_excel("/Users/xiaojingsui/Library/CloudStorage/OneDrive-NorthwesternUniversity/Postdoc_Northwestern/Manuscripts/Sui_ProteomeConformationAging_Manuscript/tables/Table S3. Physicochemical features and functional annotations of all identified peptides and proteins.xlsx", sheet_name='Proteins', header=2)
abund = ts3.drop_duplicates('Protein ID').set_index('Protein ID')['Log₂(emPAI)'].astype(float)

PROT['wb'] = PROT.gene.map(sym2wb)
PROT['abund'] = PROT.protein_id.map(abund)
HALL_ORDER = ['Loss of proteostasis','Disabled macroautophagy','Mitochondrial dysfunction','Genomic instability','Epigenetic alterations',
              'Telomere attrition','Deregulated nutrient sensing','Altered intercellular communication','Chronic inflammation','Dysbiosis',
              'Cellular senescence','Stem cell exhaustion']
def member(df, h):
    m = df.wb.isin(hall[h])
    if h.startswith('Loss of proteostasis') and 'GO' not in h: m = m | df.gene.isin(pn_symbols)
    return m.values

rows=[]; NPERM=2000
for (ds,cond,layer), d in PROT.groupby(['dataset','condition','layer']):
    d = d.drop_duplicates('protein_id').reset_index(drop=True)
    N = len(d); alt = d.altered.values.astype(bool); n = alt.sum()
    if n < 20: continue
    # matching variable
    mv = np.log1p(d.n_quant_peptides.values) if layer=='conformation' else d.abund.values
    mv = pd.Series(mv).fillna(pd.Series(mv).median()).values
    bins = pd.qcut(mv, 10, labels=False, duplicates='drop')
    # matched sampling: same number of altered per bin
    per_bin = pd.Series(bins[alt]).value_counts()
    idx_by_bin = {b: np.where(bins==b)[0] for b in np.unique(bins)}
    samples = np.zeros((NPERM, N), bool)
    for b, k in per_bin.items():
        pool = idx_by_bin[b]
        for i in range(NPERM):
            samples[i, rng.choice(pool, size=k, replace=False)] = True
    for h in HALL_ORDER + ['Loss of proteostasis (GO-based)']:
        mem = member(d, h); K = mem.sum(); k = (mem & alt).sum()
        if K == 0:
            rows.append(dict(dataset=ds, condition=cond, layer=layer, hallmark=h, N=N, n_altered=n, K_detected=0, observed=0)); continue
        exp = n*K/N
        p_enr = hypergeom.sf(k-1, N, K, n); p_dep = hypergeom.cdf(k, N, K, n)
        perm_counts = (samples & mem).sum(1)
        exp_m = perm_counts.mean()
        p_perm = (np.sum(perm_counts >= k)+1)/(NPERM+1) if k>=exp_m else (np.sum(perm_counts <= k)+1)/(NPERM+1)
        # logistic regression altered ~ member + covariates
        X = pd.DataFrame({'member':mem.astype(float), 'log_npep':np.log1p(d.n_quant_peptides.fillna(0).values) if layer=='conformation' else 0.0,
                          'abund':pd.Series(d.abund.values).fillna(pd.Series(d.abund.values).median()).values})
        X = X.loc[:, X.std()>0]; X = sm.add_constant(X)
        try:
            fit = sm.Logit(alt.astype(float), X).fit(disp=0, maxiter=200)
            OR = float(np.exp(fit.params['member'])); p_lr = float(fit.pvalues['member'])
        except Exception: OR, p_lr = np.nan, np.nan
        rows.append(dict(dataset=ds, condition=cond, layer=layer, hallmark=h, N=N, n_altered=n, K_detected=int(K), observed=int(k),
                         expected=exp, fold=k/exp if exp>0 else np.nan, p_hyper_enrich=p_enr, p_hyper_deplete=p_dep,
                         expected_matched=exp_m, fold_matched=k/exp_m if exp_m>0 else np.nan, p_perm_matched=p_perm,
                         OR_logit_adj=OR, p_logit_adj=p_lr))
R = pd.DataFrame(rows)
# BH within condition x layer across the 12 hallmarks (two-sided hypergeometric = 2*min)
R['p_hyper_2s'] = np.minimum(1, 2*np.minimum(R.p_hyper_enrich, R.p_hyper_deplete))
def bh(g):
    m = g.hallmark.isin(HALL_ORDER) & g.p_hyper_2s.notna()
    g['FDR_hyper'] = np.nan; g.loc[m,'FDR_hyper'] = multipletests(g.loc[m,'p_hyper_2s'], method='fdr_bh')[1]
    m2 = g.hallmark.isin(HALL_ORDER) & g.p_perm_matched.notna()
    g['FDR_perm_matched'] = np.nan; g.loc[m2,'FDR_perm_matched'] = multipletests(g.loc[m2,'p_perm_matched'], method='fdr_bh')[1]
    return g
R = R.groupby(['dataset','condition','layer'], group_keys=False).apply(bh)
R.to_csv('hallmarks/hallmark_enrichment_all_conditions.csv', index=False)
print(R.shape)
