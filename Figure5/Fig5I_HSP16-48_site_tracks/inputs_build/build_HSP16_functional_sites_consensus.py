"""
Fig 5I input builder - consensus functional-site residues (pocket, dimer interface, I-X-I motif) from 26 sHSP crystal/cryo-EM structures (TM-align + contact analysis), mapped onto HSP-16.48.
Paths of the form <INPUT_DIR>/... refer to the input files of this step (structure files downloaded
from the RCSB PDB and outputs of the preceding steps; see the README of this figure folder).
"""
import os, re, requests, numpy as np, pandas as pd
from collections import defaultdict, Counter
from Bio.PDB import MMCIFParser, NeighborSearch
from Bio.PDB.Polypeptide import three_to_index, index_to_one
from Bio import Align
from Bio.Align import substitution_matrices
from tmtools import tm_align

os.makedirs('pdb', exist_ok=True)

SEL = {
    '4YDZ': ('C. elegans SIP-1', 'metazoa'),
    '4M5S': ('human HSPB5 ACD + IXI peptide', 'metazoa'),
    '3L1G': ('human HSPB5 ACD', 'metazoa'),
    '3L1E': ('bovine HSPB4 ACD+CTR', 'metazoa'),
    '9U4L': ('human HSPB4 hexamer', 'metazoa'),
    '9BEE': ('human HSPB5 dimer', 'metazoa'),
    '6GJH': ('human HSPB1 ACD + peptides', 'metazoa'),
    '4MJH': ('human HSPB1 ACD', 'metazoa'),
    '9EF3': ('human HSPB1', 'metazoa'),
    '4JUS': ('human HSPB6', 'metazoa'),
    '5LUM': ('human HSPB6', 'metazoa'),
    '6F2R': ('human HSPB2/HSPB3', 'metazoa'),
    '1GME': ('wheat Hsp16.9 12-mer', 'plant'),
    '5DS1': ('pea Hsp17.1', 'plant'),
    '5DS2': ('pea Hsp18.1', 'plant'),
    '8WP9': ('M. jannaschii Hsp16.5 24-mer', 'archaea'),
    '3VQM': ('S. tokodaii Hsp14.0 + CTR peptide', 'archaea'),
    '3VQL': ('S. tokodaii Hsp14.0', 'archaea'),
    '3AAB': ('S. tokodaii ST1653', 'archaea'),
    '4RZK': ('S. solfataricus Hsp20', 'archaea'),
    '3W1Z': ('S. pombe Hsp16 16-mer', 'fungi'),
    '3GLA': ('Xanthomonas HspA', 'bacteria'),
    '4FEI': ('Deinococcus Hsp17.7', 'bacteria'),
    '4ZJ9': ('Salmonella AgsA', 'bacteria'),
    '5ZS3': ('M. marinum sHSP + peptide', 'bacteria'),
    '5ZUL': ('M. marinum sHSP 12-mer', 'bacteria'),
}

CIF_PATHS = {
    '4YDZ': '<INPUT_DIR>/4YDZ-assembly1.cif',
    '4M5S': '<INPUT_DIR>/4M5S-assembly1.cif',
    '3L1G': '<INPUT_DIR>/3L1G-assembly1.cif',
    '3L1E': '<INPUT_DIR>/3L1E-assembly1.cif',
    '9U4L': '<INPUT_DIR>/9U4L-assembly1.cif',
    '9BEE': '<INPUT_DIR>/9BEE-assembly1.cif',
    '6GJH': '<INPUT_DIR>/6GJH-assembly1.cif',
    '4MJH': '<INPUT_DIR>/4MJH-assembly1.cif',
    '9EF3': '<INPUT_DIR>/9EF3-assembly1.cif',
    '4JUS': '<INPUT_DIR>/4JUS-assembly1.cif',
    '5LUM': '<INPUT_DIR>/5LUM-assembly1.cif',
    '6F2R': '<INPUT_DIR>/6F2R-assembly1.cif',
    '1GME': '<INPUT_DIR>/1GME_asm.cif',
    '5DS1': '<INPUT_DIR>/5DS1-assembly1.cif',
    '5DS2': '<INPUT_DIR>/5DS2-assembly1.cif',
    '8WP9': '<INPUT_DIR>/8WP9-assembly1.cif',
    '3VQM': '<INPUT_DIR>/3VQM-assembly1.cif',
    '3VQL': '<INPUT_DIR>/3VQL-assembly1.cif',
    '3AAB': '<INPUT_DIR>/3AAB-assembly1.cif',
    '4RZK': '<INPUT_DIR>/4RZK-assembly1.cif',
    '3W1Z': '<INPUT_DIR>/3W1Z-assembly1.cif',
    '3GLA': '<INPUT_DIR>/3GLA-assembly1.cif',
    '4FEI': '<INPUT_DIR>/4FEI-assembly1.cif',
    '4ZJ9': '<INPUT_DIR>/4ZJ9-assembly1.cif',
    '5ZS3': '<INPUT_DIR>/5ZS3-assembly1.cif',
    '5ZUL': '<INPUT_DIR>/5ZUL-assembly1.cif',
}

P = MMCIFParser(QUIET=True)

def load_asm(pid):
    f = CIF_PATHS[pid]
    return P.get_structure(pid, f)[0]

def aa1(res):
    try: return index_to_one(three_to_index(res.get_resname()))
    except Exception: return 'X'

def chain_data(ch):
    res = [r for r in ch if r.id[0] == ' ' and 'CA' in r]
    return res, ''.join(aa1(r) for r in res), np.array([r['CA'].coord for r in res], float)

# reference: SIP-1 chain A of 4YDZ
ref = load_asm('4YDZ')
refch = [c for c in ref if c.id == 'A'][0]
rres, rseq, rxyz = chain_data(refch)
rnum = [r.id[1] for r in rres]

def map_to_ref(seq, xyz):
    """TM-align chain onto SIP-1 ref; return dict residue_index->SIP-1 number, tm score"""
    t = tm_align(xyz, rxyz, seq, rseq)
    i = j = 0; mp = {}
    for a, b in zip(t.seqxA, t.seqyA):
        if a != '-' and b != '-': mp[i] = rnum[j]
        if a != '-': i += 1
        if b != '-': j += 1
    return mp, t.tm_norm_chain1, t.tm_norm_chain2

IXI = re.compile(r'[IVL].[IVL]')

def analyse(pid):
    m = load_asm(pid); info = {}; pepchains = set()
    for ch in m:
        res, seq, xyz = chain_data(ch)
        if len(res) < 40:
            if IXI.search(seq): pepchains.add(ch.id); info[ch.id] = dict(peptide=True, seq=seq, res=res)
            continue
        mp, t1, t2 = map_to_ref(seq, xyz)
        acd = [i for i, v in mp.items() if 46 <= v <= 127]
        if t1 < 0.4 or len(acd) < 50: continue
        a0, a1 = min(acd), max(acd)
        seg = {}
        for i, r in enumerate(res):
            seg[r.id[1]] = 'NTR' if i < a0 else ('CTR' if i > a1 else 'ACD')
        info[ch.id] = dict(peptide=False, seq=seq, res=res, mp={res[i].id[1]: v for i, v in mp.items()}, seg=seg, tm=t1,
                           ctr_seq=seq[a1 + 1:], ctr_start=res[a1 + 1].id[1] if a1 + 1 < len(res) else None)
    prot = [c for c in info if not info[c]['peptide']]
    atoms = [a for c in m for a in c.get_atoms() if c.id in info and a.element != 'H']
    pairs = NeighborSearch(atoms).search_all(4.0, 'R')
    acdacd = Counter(); C = defaultdict(lambda: defaultdict(set))
    for r1, r2 in pairs:
        c1, c2 = r1.get_parent().id, r2.get_parent().id
        if c1 == c2: continue
        for (ca, ra, cb, rb) in ((c1, r1, c2, r2), (c2, r2, c1, r1)):
            if ca not in info or cb not in info: continue
            if info[ca]['peptide']: continue
            sa = info[ca]['seg'].get(ra.id[1]); sb = 'PEP' if info[cb]['peptide'] else info[cb]['seg'].get(rb.id[1])
            if sa is None or sb is None: continue
            C[(ca, ra.id[1])][sb].add(cb)
            if sa == 'ACD' and sb == 'ACD': acdacd[(ca, cb)] += 1
    partner = {c: max(((p, n) for (a, p), n in acdacd.items() if a == c), key=lambda x: x[1], default=(None, 0)) for c in prot}
    out = []
    for c in prot:
        I = info[c]; pc, pn = partner[c]
        for r in I['res']:
            n = r.id[1]; s = I['seg'][n]; v = I['mp'].get(n); k = C.get((c, n), {})
            pocket = s == 'ACD' and (bool(k.get('CTR')) or bool(k.get('PEP')))
            dimer = s == 'ACD' and pn >= 20 and pc in k.get('ACD', set())
            motif = s == 'CTR' and bool(k.get('ACD'))
            out.append(dict(pdb=pid, chain=c, resnum=n, aa=aa1(r), seg=s, sip1=v, pocket=pocket, dimer=dimer, motif=motif, partner_contacts=pn))
    return pd.DataFrame(out), info

ALL = []; INFO = {}
for pid in SEL:
    try:
        d, inf = analyse(pid); ALL.append(d); INFO[pid] = inf
    except Exception as e:
        print(pid, 'ERR', type(e).__name__, str(e)[:120])

ALL = pd.concat(ALL, ignore_index=True)
ALL.to_csv('shsp_contacts_all_structures.csv', index=False)

A = ALL[ALL.seg == 'ACD'].dropna(subset=['sip1']).copy(); A['sip1'] = A.sip1.astype(int)
A['group'] = A.pdb.map(lambda p: 'metazoa' if SEL[p][1] == 'metazoa' else 'non-metazoa')

def per_struct(flag):
    g = A.groupby(['pdb', 'sip1'])[flag].agg(['mean', 'size']).reset_index()
    g = g[g['size'] >= 1]; g['on'] = g['mean'] >= 0.5
    has = g.groupby('pdb').on.any(); g = g[g.pdb.isin(has[has].index)]
    return g

tabs = {}
for flag in ['pocket', 'dimer']:
    g = per_struct(flag); g['group'] = g.pdb.map(lambda p: 'metazoa' if SEL[p][1] == 'metazoa' else 'non-metazoa')
    n_all = g.pdb.nunique(); n_met = g[g.group == 'metazoa'].pdb.nunique(); n_non = n_all - n_met
    f = g.groupby('sip1').on.sum().rename('n_all').to_frame()
    f['n_met'] = g[g.group == 'metazoa'].groupby('sip1').on.sum(); f['n_non'] = g[g.group == 'non-metazoa'].groupby('sip1').on.sum()
    f = f.fillna(0).astype(int); f['f_all'] = f.n_all / n_all; f['f_met'] = f.n_met / n_met; f['f_non'] = f.n_non / n_non
    f['aa'] = [rseq[rnum.index(i)] if i in rnum else '?' for i in f.index]
    tabs[flag] = (f, n_all, n_met, n_non)

def motif_offsets(pid):
    m = load_asm(pid); inf = INFO[pid]
    atoms = [a for c in m for a in c.get_atoms() if c.id in inf and a.element != 'H']
    pairs = NeighborSearch(atoms).search_all(4.0, 'R')
    touch = defaultdict(set)
    for r1, r2 in pairs:
        c1, c2 = r1.get_parent().id, r2.get_parent().id
        if c1 == c2: continue
        for ca, ra, cb, rb in ((c1, r1, c2, r2), (c2, r2, c1, r1)):
            if ca not in inf or cb not in inf: continue
            if inf[cb]['peptide']: continue
            if inf[cb]['seg'].get(rb.id[1]) == 'ACD': touch[(ca, ra.id[1])].add(cb)
    offs = Counter(); nch = 0
    for c, I in inf.items():
        if I['peptide']:
            seq = I['seq']; res = I['res']
        else:
            if I['ctr_start'] is None: continue
            seq = I['ctr_seq']; res = [r for r in I['res'] if I['seg'][r.id[1]] == 'CTR']
        hit = [i for i, r in enumerate(res) if (c, r.id[1]) in touch]
        if not hit: continue
        best = None
        for mt in IXI.finditer(seq):
            score = sum(1 for i in range(mt.start(), mt.end()) if i in hit)
            if best is None or score > best[0]: best = (score, mt.start() + 1)
        if best is None or best[0] == 0: continue
        nch += 1
        for i in hit: offs[i - best[1]] += 1
    return {k: v / nch for k, v in offs.items()}, nch

MO = {}
for pid in INFO:
    o, n = motif_offsets(pid)
    if n: MO[pid] = o

F = pd.DataFrame(MO).fillna(0); F['f_all'] = (F >= 0.5).sum(axis=1) / len(MO); F['f_met'] = (F[[p for p in MO if SEL[p][1] == 'metazoa']] >= 0.5).sum(axis=1) / sum(1 for p in MO if SEL[p][1] == 'metazoa')

accs = {'hsp-16.1': 'P34696', 'hsp-16.2': 'P06582', 'hsp-16.41': 'P06581', 'hsp-16.48': 'P02513', 'sip-1': 'Q20363'}
SEQ = {g: requests.get(f'https://rest.uniprot.org/uniprotkb/{a}.fasta', timeout=30).text.split('\n', 1)[1].replace('\n', '') for g, a in accs.items()}
seqS = SEQ['sip-1']

al = Align.PairwiseAligner(); al.substitution_matrix = substitution_matrices.load('BLOSUM62'); al.open_gap_score = -10; al.extend_gap_score = -0.5; al.mode = 'global'
MAPS = {}
for g in ['hsp-16.1', 'hsp-16.2', 'hsp-16.41', 'hsp-16.48']:
    a = al.align(seqS, SEQ[g])[0]; mp = {}
    for (s0, s1), (t0, t1) in zip(*a.aligned):
        for k in range(s1 - s0): mp[s0 + k + 1] = t0 + k + 1
    MAPS[g] = mp

fp, _, _, _ = tabs['pocket']; fd, _, _, _ = tabs['dimer']
CONS = {'β4/β8 IXI pocket': sorted(fp[(fp.f_all >= 0.5) | (fp.f_met >= 0.5)].index.tolist()),
        'β6+7 dimer interface': sorted(fd[fd.f_met >= 0.5].index.tolist())}
moff = sorted(F[F.f_met >= 0.5].index.tolist())

rows = []; TRKc = {}
for g in MAPS:
    mp = MAPS[g]; s = SEQ[g]
    pocket = [mp[r] for r in CONS['β4/β8 IXI pocket'] if r in mp]; dimer = [mp[r] for r in CONS['β6+7 dimer interface'] if r in mp]
    x = mp[137]
    motif = [x + o for o in moff if 1 <= x + o <= len(s)]
    assert s[x - 2:x + 1] in ('IPI',), (g, s[x - 2:x + 1])
    TRKc[g] = [('β4/β8 IXI pocket', pocket), ('β6+7 dimer interface', dimer), ('C-term IXI motif', motif)]
    for lab, res in TRKc[g]:
        for r in res: rows.append(dict(gene=g, track=lab, residue=r, aa=s[r - 1]))

SITESc = pd.DataFrame(rows)
SITESc.to_csv('HSP16_functional_sites_consensus.csv', index=False)