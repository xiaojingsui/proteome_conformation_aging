"""ribosome_collision_occlusion: per-residue protease-probe occlusion and
PISA/Levy interface for a collided disome. Heavy imports are deferred."""
import numpy as np
import pandas as pd

ELEM_R = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80, "MG": 1.73, "ZN": 1.39,
          "K": 2.75, "NA": 2.27, "FE": 2.00, "CA": 1.95, "CL": 1.75, "SE": 1.90}
MAXASA = {"ALA": 129, "ARG": 274, "ASN": 195, "ASP": 193, "CYS": 167, "GLU": 223, "GLN": 225,
          "GLY": 104, "HIS": 224, "ILE": 197, "LEU": 201, "LYS": 236, "MET": 224, "PHE": 240,
          "PRO": 159, "SER": 155, "THR": 172, "TRP": 285, "TYR": 263, "VAL": 174, "MSE": 224}
NONRIBO_KEYWORDS = ("trna", "mrna", "nascent", "erf1", "abce", "atp binding cassette", "zak",
                    "mitogen-activated", "edf1", "endothelial differentiation", "znf598",
                    "hel2", "ligand", "water", "ion")


def disome_load(cif_paths, exclude_keywords=None, seed_roles=None):
    """Load one disome (one mmCIF, or two mmCIFs deposited as separate halves in a shared
    frame) into a flat atom table. Non-ribosomal chains (tRNA, mRNA, sensors ...) are
    dropped by entity-description keyword. Each chain is assigned to one of two ribosome
    copies by 2-means on chain centroids; `seed_roles={chain: 'A'|'B'}` fixes the labels.
    Returns dict(C, R, CH, LS, RN, DESC, PT, RO) of numpy arrays; residue numbering is
    label_seq_id (entity_poly = UniProt frame for human depositions)."""
    import gemmi
    if isinstance(cif_paths, str):
        cif_paths = [cif_paths]
    kw = tuple(exclude_keywords) if exclude_keywords is not None else NONRIBO_KEYWORDS
    C, R, CH, LS, RN, DESC, PT = [], [], [], [], [], [], []
    for path in cif_paths:
        st = gemmi.read_structure(path)
        st.setup_entities(); st.remove_alternative_conformations()
        blk = gemmi.cif.read(path).sole_block()
        ent_desc = {r[0]: gemmi.cif.as_string(r[1]) for r in blk.find("_entity.", ["id", "pdbx_description"])}
        ent_type = {r[0]: gemmi.cif.as_string(r[1]) for r in blk.find("_entity_poly.", ["entity_id", "type"])}
        ch2ent = {}
        for r in blk.find("_atom_site.", ["auth_asym_id", "label_entity_id"]):
            ch2ent.setdefault(r[0], r[1])
        tag = path.split("/")[-1].split(".")[0]
        for ch in st[0]:
            e = ch2ent.get(ch.name); d = ent_desc.get(e, "").lower(); t = ent_type.get(e, "")
            if any(k in d for k in kw):
                continue
            pt = "protein" if "polypeptide" in t else ("rna" if "ribonucleotide" in t else "other")
            if pt == "other":
                continue
            for res in ch:
                if res.het_flag == "H" and res.name != "MSE":
                    continue
                ls = res.label_seq if res.label_seq is not None else res.seqid.num
                for a in res:
                    C.append([a.pos.x, a.pos.y, a.pos.z]); R.append(ELEM_R.get(a.element.name.upper(), 1.70))
                    CH.append(f"{tag}:{ch.name}"); LS.append(ls); RN.append(res.name)
                    DESC.append(ent_desc.get(e, "")); PT.append(pt)
    S = dict(C=np.array(C, np.float32), R=np.array(R, np.float32), CH=np.array(CH), LS=np.array(LS, np.int32),
             RN=np.array(RN), DESC=np.array(DESC), PT=np.array(PT))
    S["RO"] = assign_disome_roles(S, seed_roles)
    return S


def assign_disome_roles(S, seed_roles=None):
    """Label every chain 'A' or 'B' (the two ribosome copies) by weighted 2-means on chain
    centroids. seed_roles={auth_chain: 'A'|'B'} pins known chains (e.g. the two 28S rRNAs)."""
    chs = np.unique(S["CH"]); cent = np.array([S["C"][S["CH"] == c].mean(0) for c in chs])
    w = np.array([(S["CH"] == c).sum() for c in chs], float)
    if seed_roles:
        A = cent[[i for i, c in enumerate(chs) if seed_roles.get(c.split(":")[-1]) == "A"]].mean(0)
        B = cent[[i for i, c in enumerate(chs) if seed_roles.get(c.split(":")[-1]) == "B"]].mean(0)
    else:
        i0 = int(np.argmax(w)); d = np.linalg.norm(cent - cent[i0], axis=1)
        A, B = cent[i0], cent[int(np.argmax(d * (w > w.max() * 0.3)))]
        for _ in range(10):
            lab = np.linalg.norm(cent - A, axis=1) < np.linalg.norm(cent - B, axis=1)
            A, B = np.average(cent[lab], 0, w[lab]), np.average(cent[~lab], 0, w[~lab])
    lab = {c: ("A" if np.linalg.norm(cent[i] - A) < np.linalg.norm(cent[i] - B) else "B") for i, c in enumerate(chs)}
    return np.array([lab[c] for c in S["CH"]])


def sphere_points_194():
    n = 194; i = np.arange(n) + 0.5; phi = np.arccos(1 - 2 * i / n); th = np.pi * (1 + 5 ** 0.5) * i
    return np.c_[np.cos(th) * np.sin(phi), np.sin(th) * np.sin(phi), np.cos(phi)].astype(np.float32)


def atom_sasa(Call, Rall, Ct, Rt, probe, sp):
    """Shrake-Rupley SASA of target atoms (Ct, Rt) inside the atom set (Call, Rall)."""
    from scipy.spatial import cKDTree
    tree = cKDTree(Call); maxr = float(Rall.max()) + probe; out = np.empty(len(Ct)); rr = Rt + probe
    for k, nl in enumerate(tree.query_ball_point(Ct, rr + maxr, workers=-1)):
        pts = Ct[k] + rr[k] * sp
        if nl:
            nl = np.asarray(nl)
            d2 = ((pts[:, None, :] - Call[nl][None, :, :]) ** 2).sum(-1)
            free = (d2 >= ((Rall[nl] + probe) ** 2)[None, :]).all(1).mean()
        else:
            free = 1.0
        out[k] = 4 * np.pi * rr[k] ** 2 * free
    return out


def disome_interface(S, role, probe=1.4, prefilter=15.0):
    """Track 1. Per-residue dSASA (isolated copy minus disome), 1.4 A probe, Shrake-Rupley;
    interface = dSASA > 1 A^2 (PDBePISA convention); Levy 2010 core/rim/support by rASA."""
    from scipy.spatial import cKDTree
    sp = sphere_points_194(); own = np.where(S["RO"] == role)[0]; oth = np.where(S["RO"] != role)[0]
    dmin, _ = cKDTree(S["C"][oth]).query(S["C"][own], k=1, workers=-1)
    key = np.char.add(np.char.add(S["CH"][own], "|"), S["LS"][own].astype(str))
    tgt = own[np.isin(key, list(set(key[dmin < prefilter])))]
    si = atom_sasa(S["C"][own], S["R"][own], S["C"][tgt], S["R"][tgt], probe, sp)
    sd = atom_sasa(S["C"], S["R"], S["C"][tgt], S["R"][tgt], probe, sp)
    df = pd.DataFrame(dict(chain=S["CH"][tgt], desc=S["DESC"][tgt], ptype=S["PT"][tgt], ls=S["LS"][tgt],
                           resn=S["RN"][tgt], si=si, sd=sd))
    g = df.groupby(["chain", "desc", "ptype", "ls", "resn"], as_index=False).agg(sasa_iso=("si", "sum"), sasa_dis=("sd", "sum"))
    g["dSASA"] = g.sasa_iso - g.sasa_dis; mx = g.resn.map(MAXASA)
    g["rASA_iso"] = g.sasa_iso / mx; g["rASA_dis"] = g.sasa_dis / mx
    g["interface"] = g.dSASA > 1.0
    g["levy_class"] = np.select([~g.interface, g.rASA_iso < 0.25, g.rASA_dis >= 0.25], ["non-interface", "support", "rim"], "core")
    g["role"] = role
    return g


def probe_reach_fraction(Ca, Ra, Ct, Rt, probe, grid, sp):
    """Fraction of probe-centre positions on each target atom's expanded sphere lying in free
    space connected to bulk solvent (flood fill from the box boundary on a `grid` A lattice)."""
    from scipy.spatial import cKDTree
    from scipy import ndimage
    pad = probe + 4 * grid; lo = Ca.min(0) - pad; dims = np.ceil((Ca.max(0) + pad - lo) / grid).astype(int) + 1
    G = np.stack(np.meshgrid(*[lo[i] + grid * np.arange(dims[i]) for i in range(3)], indexing="ij"), -1).reshape(-1, 3).astype(np.float32)
    dist, _ = cKDTree(Ca).query(G, k=1, workers=-1)
    lab, _ = ndimage.label((dist >= float(np.median(Ra)) + probe).reshape(dims))
    edge = set(np.unique(np.concatenate([lab[0].ravel(), lab[-1].ravel(), lab[:, 0].ravel(), lab[:, -1].ravel(),
                                         lab[:, :, 0].ravel(), lab[:, :, -1].ravel()]))) - {0}
    bulk = np.isin(lab, list(edge)); out = np.empty(len(Ct))
    for k in range(len(Ct)):
        idx = np.rint((Ct[k] + (Rt[k] + probe) * sp - lo) / grid).astype(int)
        ok = ((idx >= 0) & (idx < dims)).all(1); v = np.zeros(len(sp), bool)
        v[ok] = bulk[idx[ok, 0], idx[ok, 1], idx[ok, 2]]; out[k] = v.mean()
    return out


def disome_occlusion(S, role, probe=10.0, grid=2.0, sel_dist=45.0):
    """Track 2. occluded = reachable by the probe from bulk solvent in the isolated copy
    (reach_iso > 0) and unreachable in the disome (reach_dis == 0). probe=10 A approximates
    proteinase K. Only residues within `sel_dist` A of the partner copy are scored."""
    from scipy.spatial import cKDTree
    sp = sphere_points_194(); own = np.where(S["RO"] == role)[0]; oth = np.where(S["RO"] != role)[0]
    dmin, _ = cKDTree(S["C"][oth]).query(S["C"][own], k=1, workers=-1)
    key = np.char.add(np.char.add(S["CH"][own], "|"), S["LS"][own].astype(str))
    tgt = own[np.isin(key, list(set(key[dmin < sel_dist])))]
    fi = probe_reach_fraction(S["C"][own], S["R"][own], S["C"][tgt], S["R"][tgt], probe, grid, sp)
    fd = probe_reach_fraction(S["C"], S["R"], S["C"][tgt], S["R"][tgt], probe, grid, sp)
    df = pd.DataFrame(dict(chain=S["CH"][tgt], desc=S["DESC"][tgt], ptype=S["PT"][tgt], ls=S["LS"][tgt], resn=S["RN"][tgt], fi=fi, fd=fd))
    g = df.groupby(["chain", "desc", "ptype", "ls", "resn"], as_index=False).agg(reach_iso=("fi", "max"), reach_dis=("fd", "max"))
    g["occluded"] = (g.reach_iso > 0) & (g.reach_dis == 0); g["role"] = role; g["probe"] = probe
    return g


def disome_tracks(S, probe_occl=10.0):
    """Both copies, both tracks, merged per residue, with the A/B/C class explaining why an
    interface residue may not be occluded (see ribosome_collision_occlusion.md)."""
    parts = []
    for role in ("A", "B"):
        i = disome_interface(S, role); o = disome_occlusion(S, role, probe=probe_occl)
        m = i.merge(o[["chain", "ls", "reach_iso", "reach_dis", "occluded"]], on=["chain", "ls"], how="outer")
        parts.append(m.assign(role=role))
    T = pd.concat(parts, ignore_index=True)
    T["interface"] = T.interface.fillna(False).astype(bool); T["occluded"] = T.occluded.fillna(False).astype(bool)
    T["probe_class"] = np.select([~T.interface, T.reach_iso.isna(), T.reach_iso == 0, T.occluded],
                                 ["", "not assessed", "A: unreachable even in isolated 80S", "B: interface and occluded"],
                                 "C: contact rim, still reachable")
    return T


def transfer_residues(seq_from, seq_to, residues_from):
    """Map 1-based residue numbers between orthologues by global BLOSUM62 alignment
    (gap open -11, extend -1). Returns {res_from: res_to} for aligned (non-gap) pairs."""
    from Bio import Align
    from Bio.Align import substitution_matrices
    al = Align.PairwiseAligner(mode="global", open_gap_score=-11, extend_gap_score=-1)
    al.substitution_matrix = substitution_matrices.load("BLOSUM62")
    a = al.align(seq_from, seq_to)[0]; m = {}
    for (fb, fe), (tb, te) in zip(a.aligned[0], a.aligned[1]):
        for k in range(fe - fb):
            m[fb + k + 1] = tb + k + 1
    return {r: m[r] for r in residues_from if r in m}
