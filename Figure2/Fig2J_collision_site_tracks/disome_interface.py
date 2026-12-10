"""Residue-level collision-interface definition for mammalian disome models.

Two ribosomes A (leading/stalled) and B (colliding/trailing). For every residue of every
ribosomal component (rRNA + ribosomal proteins; factors, tRNA, mRNA, nascent chain excluded)
we compute
  * min heavy-atom distance to any ribosomal atom of the partner ribosome (cKDTree)
  * SASA in the isolated ribosome and in the disome -> dSASA (buried area) via freesasa
"""
import re, numpy as np, pandas as pd, gemmi, freesasa
from scipy.spatial import cKDTree

FACTOR_RE = re.compile(r"kinase|differentiation-related|Ubiquitin$|eRF1|ATP binding cassette|nascent|SERBP|14-3-3|"
                       r"^mRNA|tRNA|tNRA|^RNA \(", re.I)
RIBO_RE = re.compile(r"ribosomal protein|ribosomal RNA|rRNA|ribosomal subunit protein|Receptor of activated|"
                     r"KOW domain|^[ue][SL]\d+[A-Za-z]?$|^RACK1$", re.I)
VDW = {'C':1.7,'N':1.55,'O':1.52,'P':1.8,'S':1.8,'MG':1.73,'ZN':1.39}

def load_polymer_atoms(cif_path, tag):
    """Return DataFrame of heavy atoms of polymer chains with entity description."""
    doc = gemmi.cif.read(cif_path); blk = doc.sole_block()
    ent = {r[0]: r[1].strip("'\"") for r in blk.find('_entity.', ['id','pdbx_description'])}
    asym = {r[0]: r[1] for r in blk.find('_struct_asym.', ['id','entity_id'])}
    st = gemmi.read_structure(cif_path)
    rows = []
    for ch in st[0]:
        poly = ch.get_polymer()
        if len(poly) == 0: continue
        desc = ent[asym[poly.subchain_id()]]
        ptype = 'RNA' if poly.check_polymer_type() in (gemmi.PolymerType.Rna, gemmi.PolymerType.Dna, gemmi.PolymerType.DnaRnaHybrid) else 'Protein'
        for res in poly:
            for at in res:
                if at.element.name == 'H' or at.element.name == 'D': continue
                rows.append((tag, ch.name, desc, ptype, res.name, res.seqid.num, at.name, at.element.name.upper(),
                             at.pos.x, at.pos.y, at.pos.z))
    df = pd.DataFrame(rows, columns=['pdb','chain','desc','ptype','resname','resnum','atom','elem','x','y','z'])
    df['is_factor'] = df.desc.str.contains(FACTOR_RE) & ~df.desc.str.contains(RIBO_RE)
    df['is_ribo'] = df.desc.str.contains(RIBO_RE) & ~df.desc.str.contains(r"^mRNA|tRNA|tNRA", regex=True)
    return df

def assign_ribosomes(df, rrna_large_re=r"28S", rrna_small_re=r"18S"):
    """Split chains into two ribosomes using rRNA centroids: each 18S is paired to the nearer 28S;
    every other chain goes to the ribosome whose 18S/28S centroid is nearest to the chain centroid."""
    cen = df.groupby('chain')[['x','y','z']].mean()
    desc = df.groupby('chain').desc.first()
    L = [c for c in cen.index if re.search(rrna_large_re, desc[c])]
    S = [c for c in cen.index if re.search(rrna_small_re, desc[c])]
    assert len(L) == 2 and len(S) == 2, (L, S)
    # pair 18S to 28S by minimum total centroid distance
    d = np.array([[np.linalg.norm(cen.loc[s].values - cen.loc[l].values) for l in L] for s in S])
    pairing = [(S[0], L[0]), (S[1], L[1])] if d[0,0] + d[1,1] <= d[0,1] + d[1,0] else [(S[0], L[1]), (S[1], L[0])]
    rib = {}
    for k, (s, l) in enumerate(pairing):
        rib[s] = k; rib[l] = k
    # every other chain: ribosome whose rRNA it contacts most (atoms within 5 A)
    trees = {k: cKDTree(df[df.chain.isin([s, l])][['x','y','z']].values) for k, (s, l) in enumerate(pairing)}
    for c in cen.index:
        if c in rib: continue
        xyz = df[df.chain == c][['x','y','z']].values
        n = [sum(len(v) for v in trees[k].query_ball_point(xyz, 5.0)) for k in (0, 1)]
        rib[c] = int(np.argmax(n))
    return df.chain.map(rib).values, pairing

def per_residue_min_distance(df, grpcol='rib', cutoff=15.0):
    """For each residue in each ribosome, min heavy-atom distance to ribosomal atoms of the other ribosome."""
    out = []
    for me, other in ((0, 1), (1, 0)):
        A = df[(df[grpcol] == me)]
        B = df[(df[grpcol] == other) & df.is_ribo]
        tree = cKDTree(B[['x','y','z']].values)
        dist, idx = tree.query(A[['x','y','z']].values, k=1, distance_upper_bound=cutoff)
        A = A.assign(dmin=dist, partner_idx=idx)
        Bv = B.reset_index(drop=True)
        ok = np.isfinite(A.dmin.values)
        A['partner_chain'] = np.where(ok, Bv.chain.values[np.clip(A.partner_idx.values, 0, len(Bv)-1)], None)
        A['partner_desc'] = np.where(ok, Bv.desc.values[np.clip(A.partner_idx.values, 0, len(Bv)-1)], None)
        A['partner_resnum'] = np.where(ok, Bv.resnum.values[np.clip(A.partner_idx.values, 0, len(Bv)-1)], -1)
        g = A.groupby(['pdb','chain','desc','ptype','resname','resnum'], sort=False)
        r = g.dmin.min().rename('min_dist').reset_index()
        i = g.dmin.idxmin()
        r['partner_chain'] = A.loc[i, 'partner_chain'].values
        r['partner_desc'] = A.loc[i, 'partner_desc'].values
        r['partner_resnum'] = A.loc[i, 'partner_resnum'].values
        r['rib'] = me
        out.append(r)
    return pd.concat(out, ignore_index=True)

def _sasa(coords, radii):
    res = freesasa.calcCoord(coords.ravel().tolist(), radii.tolist(),
                             freesasa.Parameters({'algorithm': freesasa.LeeRichards, 'n-slices': 20}))
    return np.array([res.atomArea(i) for i in range(len(radii))])

def per_residue_dsasa(df, grpcol='rib'):
    """SASA of each ribosome alone (ribosomal atoms only) vs in the disome; per-residue buried area."""
    R = df[df.is_ribo].reset_index(drop=True)
    radii = R.elem.map(VDW).fillna(1.7).values.astype(float)
    xyz = R[['x','y','z']].values.astype(float)
    sasa_complex = _sasa(xyz, radii)
    sasa_alone = np.empty(len(R))
    for k in (0, 1):
        m = (R[grpcol] == k).values
        sasa_alone[m] = _sasa(xyz[m], radii[m])
    R = R.assign(sasa_alone=sasa_alone, sasa_complex=sasa_complex)
    g = R.groupby(['pdb','chain','resnum'], sort=False)[['sasa_alone','sasa_complex']].sum().reset_index()
    g['dSASA'] = g.sasa_alone - g.sasa_complex
    return g
