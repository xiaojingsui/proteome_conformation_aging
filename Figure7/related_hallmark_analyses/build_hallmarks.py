# Build documented C. elegans gene sets for the 12 hallmarks of aging (Lopez-Otin 2023)
import pandas as pd, numpy as np, gzip, re, json, os
from collections import defaultdict
PN_CSV="/Users/xiaojingsui/Library/CloudStorage/OneDrive-NorthwesternUniversity/Postdoc_Northwestern/Collaborate with Miguel/summary/resource/celegans_pn_working_ver_with_symbols_20250331.csv"

# --- ontology ---
parents=defaultdict(set); names={}; obsolete=set(); alt={}
cur=None
for line in open('data/go-basic.obo'):
    line=line.rstrip('\n')
    if line=='[Term]': cur=None; continue
    if line.startswith('id: GO:'): cur=line[4:]; continue
    if cur is None: continue
    if line.startswith('name: '): names[cur]=line[6:]
    elif line.startswith('is_a: '): parents[cur].add(line[6:16])
    elif line.startswith('relationship: part_of '): parents[cur].add(line.split()[2])
    elif line.startswith('is_obsolete: true'): obsolete.add(cur)
    elif line.startswith('alt_id: '): alt[line[8:]]=cur
anc_cache={}
def ancestors(t):
    if t in anc_cache: return anc_cache[t]
    out=set()
    stack=[t]
    while stack:
        x=stack.pop()
        for p in parents.get(x,()):
            if p not in out: out.add(p); stack.append(p)
    anc_cache[t]=out; return out

# --- annotations (WormBase GAF) ---
gene_terms=defaultdict(set); symbol_to_wb={}
with gzip.open('data/wb.gaf.gz','rt') as f:
    for line in f:
        if line.startswith('!'): continue
        c=line.rstrip('\n').split('\t')
        if 'NOT' in c[3].split('|'): continue
        if c[11]!='gene' and not c[11].startswith('protein'): pass
        wb=c[1]; sym=c[2]; go=alt.get(c[4],c[4])
        gene_terms[wb].add(go)
        symbol_to_wb[sym]=wb
        for s in c[10].split('|'):
            if s: symbol_to_wb.setdefault(s,wb)
# closure
gene_closed={g:set().union(*[ancestors(t)|{t} for t in ts]) for g,ts in gene_terms.items()}
print('GAF genes', len(gene_closed), 'symbols', len(symbol_to_wb))

# --- hallmark definitions (GO BP proxies) ---
HALLMARKS = {
 'Genomic instability': ['GO:0006281','GO:0006974'],                 # DNA repair; DNA damage response
 'Telomere attrition': ['GO:0032200','GO:0000723'],                  # telomere organization; telomere maintenance
 'Epigenetic alterations': ['GO:0006325','GO:0040029'],  # chromatin organization; epigenetic regulation of gene expression
 'Loss of proteostasis': ['__PN__'],                                 # curated PN list (primary definition)
 'Disabled macroautophagy': ['GO:0006914'],                          # autophagy
 'Deregulated nutrient sensing': ['GO:0008286','GO:0031929','GO:0031667'],  # insulin receptor signaling; TOR signaling; response to nutrient levels
 'Mitochondrial dysfunction': ['GO:0007005','GO:0045333','GO:0006119'],    # mitochondrion organization; cellular respiration; oxidative phosphorylation
 'Cellular senescence': ['GO:0090398','GO:0090399','GO:0090400'],   # cellular senescence; replicative senescence; stress-induced premature senescence
 'Stem cell exhaustion': ['GO:0019827','GO:0048863','GO:0030718','GO:0072089'],  # stem cell population maintenance; stem cell differentiation; germ-line stem cell population maintenance; stem cell proliferation
 'Altered intercellular communication': ['GO:0007267'],              # cell-cell signaling
 'Chronic inflammation': ['GO:0045087','GO:0006954'],                # innate immune response; inflammatory response
 'Dysbiosis': ['GO:0009617'],                                        # response to bacterium
}
# GO-based alternative for proteostasis (sensitivity analysis)
HALLMARKS_ALT_PN = ['GO:0006457','GO:0006511','GO:0006986','GO:0016236']  # protein folding; ubiquitin-dependent protein catabolic process; response to unfolded protein; macroautophagy

pn = pd.read_csv(PN_CSV); pn_symbols=set(pn['symbol_ncbi'].dropna().astype(str).str.strip())
pn_wb = {symbol_to_wb[s] for s in pn_symbols if s in symbol_to_wb}
print('PN symbols', len(pn_symbols), 'mapped to WB', len(pn_wb))

def genes_for(terms):
    if terms==['__PN__']: return set(pn_wb)
    tset=set(terms); return {g for g,cl in gene_closed.items() if cl & tset}
hall_genes = {h:genes_for(t) for h,t in HALLMARKS.items()}
hall_genes['Loss of proteostasis (GO-based)'] = genes_for(HALLMARKS_ALT_PN)
defs = pd.DataFrame([{'hallmark':h,'GO_terms':';'.join(t),'GO_names':';'.join(names.get(x,'curated PN list') for x in t),'n_genes_genome':len(hall_genes[h])} for h,t in HALLMARKS.items()]+
                    [{'hallmark':'Loss of proteostasis (GO-based)','GO_terms':';'.join(HALLMARKS_ALT_PN),'GO_names':';'.join(names[x] for x in HALLMARKS_ALT_PN),'n_genes_genome':len(hall_genes['Loss of proteostasis (GO-based)'])}])
print(defs.to_string(index=False))
# overlap between hallmark sets (Jaccard)
hs=list(HALLMARKS); J=pd.DataFrame(index=hs,columns=hs,dtype=float)
for a in hs:
    for b in hs:
        A,B=hall_genes[a],hall_genes[b]; J.loc[a,b]=len(A&B)/len(A|B) if A|B else np.nan
os.makedirs('hallmarks',exist_ok=True)
defs.to_csv('hallmarks/hallmark_definitions.csv',index=False); J.round(3).to_csv('hallmarks/hallmark_set_jaccard.csv')
json.dump({h:sorted(g) for h,g in hall_genes.items()}, open('hallmarks/hallmark_genes_WB.json','w'))
json.dump(symbol_to_wb, open('hallmarks/symbol_to_wb.json','w'))
print(J.round(2).to_string())
