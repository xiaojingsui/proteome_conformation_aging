"""
Ca displacement painted on the substrate-engaged human 26S proteasome
=====================================================================
Original figure pipeline (5GJR -> 6MSK, all subunits) with the segments 5GJR does
not model - Rpn1 1-105 and the Rpn3 gaps - added from a second substrate-free
deposition, 9NKF. Which subunits get spliced is set by SPLICE below.

Outputs, written next to this script:
  PSM_displacement_resting_vs_ED2_Rpn1Nterm.csv       per-residue table, source_pair column
  proteasome_map_6MSE_displacement_Rpn1Nterm.defattr  ChimeraX residue attribute
  proteasome_map_6MSE_displacement_Rpn1Nterm.cxc      ChimeraX render script

Structures
  6MSK  substrate-engaged human 26S, state E_D2 (Dong et al. 2019)      3.2 A   values
  6MSE  substrate-engaged human 26S, state E_B  (Dong et al. 2019)      3.3 A   render geometry
  5GJR  human 26S resting state (Huang et al. 2016)                     3.5 A   substrate-free ref
  9NKF  human substrate-free 26S, ATPgS + MG-132, SA-like, composite    2.9 A   substrate-free ref, Rpn1 1-105 only

Why a second substrate-free structure: a residue is coloured only if BOTH the free
and the engaged model resolve it, and 5GJR leaves parts of the RP unmodelled - its
Rpn1 starts at residue 106, its Rpn3 starts at 57 and breaks four more times. Those
residues had no value and rendered in the no-value grey. 9NKF resolves them.

Method (identical for both pairs)
  1. Chain -> subunit maps with author-numbering offsets (below). The 9NKF map is
     derived from the 6MSK map by pairwise alignment of each shared chain, because
     9NKF numbers several alpha/beta chains one residue off from 6MSK.
  2. Each CP subunit is present twice; the RP-proximal copy is identified by
     centroid distance to the Rpt-ring centroid, per subunit, in each deposition.
  3. Superposition (Kabsch) on the RP-proximal beta ring - the immobile reference
     frame in which the regulatory particle switches. The prox-prox and prox-dist
     ring pairings are both tried and the lower-RMSD one kept.
       5GJR -> 6MSK : prox-prox, 1443 Ca, RMSD 1.40 A
       9NKF -> 6MSK : prox-prox, 1435 Ca, RMSD 1.03 A
  4. disp_global    = |Ca_engaged(free frame) - Ca_free|
     disp_intrinsic = same after superposing that subunit on its own free conformer
  5. Values keyed to 6MSE chain/residue numbering for the render.

Caveat: 5GJR and 9NKF are independent resting-state depositions and Rpn1 does not
sit identically in the two. Where both model Rpn1 (106-889) the two displacement
profiles differ by 9.3 A (median, 95th pct 24.8 A) against a ~45 A signal, and the
splice steps 3.7 A between residues 105 and 106. Read the added segment as "moves
as much as the rest of Rpn1", not as a single-A number comparable to its neighbours.
"""
import json
import os
import urllib.request

import numpy as np
import pandas as pd
from Bio import Align
from Bio.PDB import MMCIFParser

FREE_MAIN, FREE_RPN1, ENGAGED, GEOMETRY = "5GJR", "9NKF", "6MSK", "6MSE"
# Subunits whose 5GJR-unmodelled residues are taken from FREE_RPN1 instead.
# An explicit residue list is used verbatim; None means "every residue of that
# subunit that 5GJR does not model and the other two structures do".
SPLICE = {"Rpn1": list(range(1, 106)),   # 5GJR's Rpn1 starts at 106
          "Rpn3": None}                  # 5GJR's Rpn3 starts at 57 and breaks 4 times
STRUCT_DIR = "struct"
PALETTE = ("0,#f4f4f4:11.25,#bbbbbb:22.5,#787878:33.75,#393939:45,#0a0a0a")
VIEW = ("-0.21081,0.96803,-0.13597,101.93,0.82151,0.10006,-0.56134,-240.11,"
        "-0.52979,-0.23003,-0.81634,-443.47")

# chain -> [subunit, author-numbering offset]; canonical residue = author + offset
SUBUNIT_MAP = {"5GJR": {"C": ["a2",1],"r": ["b4",0],"u": ["b7",45],"P": ["Rpn5",0],"e": ["b5",59],"S": ["Rpn3",0],"i": ["a2",1],"o": ["b1",34],"O": ["Rpn9",0],"W": ["Rpn10",0],"f": ["b6",28],"b": ["b2",43],"K": ["Rpt3",0],"V": ["Rpn11",0],"Z": ["Rpn1",0],"q": ["b3",0],"D": ["a3",0],"m": ["a6",0],"Y": ["Sem1",0],"c": ["b3",0],"J": ["Rpt6",0],"s": ["b5",59],"F": ["a5",0],"Q": ["Rpn6",0],"d": ["b4",0],"t": ["b6",28],"g": ["b7",45],"U": ["Rpn8",0],"L": ["Rpt4",0],"M": ["Rpt5",0],"X": ["a7",1],"h": ["a1",0],"R": ["Rpn7",0],"k": ["a4",0],"n": ["a7",1],"T": ["Rpn12",0],"E": ["a4",0],"B": ["a1",0],"N": ["Rpn2",0],"I": ["Rpt2",0],"j": ["a3",0],"H": ["Rpt1",0],"a": ["b1",34],"G": ["a6",0],"p": ["b2",43],"l": ["a5",0]},"6MSK": {"C": ["Rpt6",0],"r": ["b5",59],"P": ["b3",0],"e": ["Sem1",0],"p": ["b3",0],"S": ["b6",28],"i": ["a3",0],"o": ["b2",43],"O": ["b2",43],"W": ["Rpn5",0],"f": ["Rpn1",0],"b": ["Rpn10",0],"K": ["a5",0],"V": ["Rpn3",0],"q": ["b4",0],"D": ["Rpt3",0],"m": ["a7",1],"Y": ["Rpn7",0],"c": ["Rpn11",0],"J": ["a4",0],"Q": ["b4",0],"F": ["Rpt5",0],"L": ["a6",0],"U": ["Rpn2",0],"d": ["Rpn12",93],"g": ["a1",0],"s": ["b6",28],"t": ["b7",45],"M": ["a7",1],"X": ["Rpn6",0],"h": ["a2",0],"R": ["b5",59],"k": ["a5",0],"n": ["b1",34],"T": ["b7",45],"E": ["Rpt4",0],"B": ["Rpt2",0],"N": ["b1",34],"I": ["a3",0],"j": ["a4",0],"H": ["a2",0],"a": ["Rpn9",0],"A": ["Rpt1",0],"G": ["a1",0],"Z": ["Rpn8",0],"l": ["a6",0]}}


# ---------------------------------------------------------------- structures
def fetch(pdb_id):
    os.makedirs(STRUCT_DIR, exist_ok=True)
    path = os.path.join(STRUCT_DIR, f"{pdb_id}.cif")
    if not os.path.exists(path):
        urllib.request.urlretrieve(f"https://files.rcsb.org/download/{pdb_id}.cif", path)
    return path


PATHS = {p: fetch(p) for p in (FREE_MAIN, FREE_RPN1, ENGAGED, GEOMETRY)}
parser = MMCIFParser(QUIET=True)
MODEL = {p: parser.get_structure(p, PATHS[p])[0] for p in PATHS}


def ca_sequence(model, chain_id):
    """(one-letter sequence, [author residue numbers]) over residues with a CA."""
    from Bio.PDB.Polypeptide import protein_letters_3to1 as three_to_one
    seq, nums = [], []
    for res in model[chain_id]:
        if res.id[0] != " " or "CA" not in res:
            continue
        seq.append(three_to_one.get(res.get_resname().strip().upper(), "X"))
        nums.append(res.id[1])
    return "".join(seq), nums


def derive_map(reference_pdb, target_pdb):
    """Copy the reference chain->subunit map onto target_pdb, re-deriving offsets."""
    aligner = Align.PairwiseAligner(mode="global", open_gap_score=-11, extend_gap_score=-1)
    aligner.substitution_matrix = Align.substitution_matrices.load("BLOSUM62")
    target_chains = {c.id for c in MODEL[target_pdb]}
    out = {}
    for chain_id, (subunit, offset) in SUBUNIT_MAP[reference_pdb].items():
        if chain_id not in target_chains:
            continue
        seq_t, num_t = ca_sequence(MODEL[target_pdb], chain_id)
        seq_r, num_r = ca_sequence(MODEL[reference_pdb], chain_id)
        if min(len(seq_t), len(seq_r)) < 20:
            continue
        idx_t, idx_r = aligner.align(seq_t, seq_r)[0].indices
        deltas = [num_r[j] - num_t[i] for i, j in zip(idx_t, idx_r) if i >= 0 and j >= 0]
        shift, count = np.unique(deltas, return_counts=True)
        out[chain_id] = [subunit, int(shift[count.argmax()]) + offset]
    return out


SUBUNIT_MAP[FREE_RPN1] = derive_map(ENGAGED, FREE_RPN1)


# ---------------------------------------------------------------- geometry
def runs(numbers):
    """[1,2,3,7,8] -> '1-3, 7-8'"""
    if not numbers:
        return "none"
    out, start = [], numbers[0]
    for a, b in zip(numbers, numbers[1:]):
        if b > a + 1:
            out.append((start, a))
            start = b
    out.append((start, numbers[-1]))
    return ", ".join(f"{a}-{b}" if b > a else str(a) for a, b in out)


def kabsch(P, Q):
    """rotation + translation mapping P onto Q (row vectors)"""
    pc, qc = P.mean(0), Q.mean(0)
    U, _, Vt = np.linalg.svd((P - pc).T @ (Q - qc))
    R = Vt.T @ np.diag([1, 1, np.sign(np.linalg.det(Vt.T @ U.T))]) @ U.T
    return R, qc - R @ pc


def ca_coords(pdb_id):
    """{subunit: {chain: {canonical residue: CA xyz}}}"""
    out = {}
    for chain_id, (subunit, offset) in SUBUNIT_MAP[pdb_id].items():
        out.setdefault(subunit, {})[chain_id] = {
            res.id[1] + offset: np.array(res["CA"].coord, float)
            for res in MODEL[pdb_id][chain_id] if res.id[0] == " " and "CA" in res}
    return out


COORDS = {p: ca_coords(p) for p in (FREE_MAIN, FREE_RPN1, ENGAGED)}


def rpt_ring_centroid(pdb_id):
    pts = [atom.coord for chain_id, (subunit, _) in SUBUNIT_MAP[pdb_id].items()
           if subunit.startswith("Rpt")
           for res in MODEL[pdb_id][chain_id] if res.id[0] == " " for atom in res]
    return np.mean(pts, axis=0)


def ring_split(pdb_id, prefix="b"):
    """Per CP subunit, which of its two copies is RP-proximal and which is distal."""
    centre = rpt_ring_centroid(pdb_id)
    grouped = {}
    for chain_id, (subunit, _) in SUBUNIT_MAP[pdb_id].items():
        if not (len(subunit) == 2 and subunit[0] == prefix and subunit[1].isdigit()):
            continue
        cen = np.mean([a.coord for r in MODEL[pdb_id][chain_id] if r.id[0] == " " for a in r], axis=0)
        grouped.setdefault(subunit, []).append((float(np.linalg.norm(cen - centre)), chain_id))
    proximal = {s: sorted(v)[0][1] for s, v in grouped.items()}
    distal = {s: sorted(v)[-1][1] for s, v in grouped.items()}
    return proximal, distal


def reference_frame(free_pdb, engaged_pdb):
    """Kabsch transform onto the RP-proximal beta ring, ring pairing chosen by RMSD."""
    free_prox, _ = ring_split(free_pdb)
    eng_prox, eng_dist = ring_split(engaged_pdb)
    best = None
    for label, eng_ring in (("prox-prox", eng_prox), ("prox-dist", eng_dist)):
        P, Q = [], []
        for subunit, free_chain in free_prox.items():
            free_ca = COORDS[free_pdb][subunit][free_chain]
            eng_ca = COORDS[engaged_pdb][subunit][eng_ring[subunit]]
            for resi in sorted(set(free_ca) & set(eng_ca)):
                P.append(free_ca[resi])
                Q.append(eng_ca[resi])
        P, Q = np.array(P), np.array(Q)
        R, t = kabsch(P, Q)
        rmsd = float(np.sqrt((((R @ P.T).T + t - Q) ** 2).sum(1).mean()))
        if best is None or rmsd < best[1]:
            best = (label, rmsd, R, t, len(P), eng_ring)
    label, rmsd, R, t, n, eng_ring = best
    print(f"{free_pdb} -> {engaged_pdb} frame: {label}, {n} Ca, RMSD {rmsd:.2f} A")
    return R, t, eng_ring


def chain_pairs(free_pdb, engaged_pdb, eng_beta_ring):
    """Ring-consistent CP pairs (RP-proximal alpha and beta copies) plus one pair
    per RP subunit — the chain set the original figure measured."""
    free_beta, _ = ring_split(free_pdb, "b")
    free_alpha, _ = ring_split(free_pdb, "a")
    eng_alpha, _ = ring_split(engaged_pdb, "a")
    pairs = [(s, free_beta[s], eng_beta_ring[s]) for s in free_beta]
    pairs += [(s, free_alpha[s], eng_alpha[s]) for s in free_alpha]
    for subunit in set(COORDS[free_pdb]) & set(COORDS[engaged_pdb]):
        if len(subunit) == 2 and subunit[0] in "ab" and subunit[1].isdigit():
            continue
        pairs.append((subunit, list(COORDS[free_pdb][subunit])[0],
                      list(COORDS[engaged_pdb][subunit])[0]))
    return pairs


def subunit_displacement(free_pdb, engaged_pdb, R, t, pairs, subunits=None, min_shared=30):
    """Per-residue global (frame) and intrinsic (own-frame) Ca displacement."""
    rows = []
    for subunit, free_chain, eng_chain in pairs:
        if subunits is not None and subunit not in subunits:
            continue
        free_ca = COORDS[free_pdb][subunit][free_chain]
        eng_ca = COORDS[engaged_pdb][subunit][eng_chain]
        shared = sorted(set(free_ca) & set(eng_ca))
        if len(shared) < min_shared:
            continue
        P = np.array([free_ca[i] for i in shared])
        Q = np.array([eng_ca[i] for i in shared])
        R_own, t_own = kabsch(P, Q)
        rows.append(pd.DataFrame({
            "subunit": subunit, "residue": shared,
            "disp_global_A": np.linalg.norm((R @ P.T).T + t - Q, axis=1),
            "disp_intrinsic_A": np.linalg.norm((R_own @ P.T).T + t_own - Q, axis=1)}))
    table = pd.concat(rows, ignore_index=True)
    return table.groupby(["subunit", "residue"], as_index=False).agg(
        disp_global_A=("disp_global_A", "min"), disp_intrinsic_A=("disp_intrinsic_A", "min"))


# ---------------------------------------------------------------- displacement
R_main, t_main, ring_main = reference_frame(FREE_MAIN, ENGAGED)
disp = subunit_displacement(FREE_MAIN, ENGAGED, R_main, t_main,
                            chain_pairs(FREE_MAIN, ENGAGED, ring_main))
disp["source_pair"] = f"{FREE_MAIN}->{ENGAGED}"

R_second, t_second, ring_second = reference_frame(FREE_RPN1, ENGAGED)
second = subunit_displacement(FREE_RPN1, ENGAGED, R_second, t_second,
                              chain_pairs(FREE_RPN1, ENGAGED, ring_second), subunits=set(SPLICE))

added, splice_report, splice_caveat_lines = [], [], []
for subunit, residues in SPLICE.items():
    have = set(disp.query("subunit == @subunit").residue)
    block = second.query("subunit == @subunit")
    block = block[block.residue.isin(residues)] if residues is not None \
        else block[~block.residue.isin(have)]
    block = block.assign(source_pair=f"{FREE_RPN1}->{ENGAGED}")
    added.append(block)
    both = block.residue.isin(have).sum()
    assert both == 0, f"{subunit}: {both} spliced residues already had a 5GJR value"
    shared = second.query("subunit == @subunit").merge(
        disp.query("subunit == @subunit"), on="residue", suffixes=("_second", "_main"))
    offset = (shared.disp_global_A_second - shared.disp_global_A_main).abs()
    splice_caveat_lines.append(
        f"#       {subunit:<5} {len(shared)} shared residues, median disagreement "
        f"{offset.median():.1f} A, 95th pct {np.percentile(offset, 95):.1f} A")
    splice_report.append(
        f"{subunit}: +{len(block)} residues ({runs(sorted(block.residue))}), "
        f"median {block.disp_global_A.median():.1f} A, "
        f"range {block.disp_global_A.min():.1f}-{block.disp_global_A.max():.1f} A; "
        f"where both free references model it (n={len(shared)}) they differ by "
        f"{offset.median():.1f} A median, {np.percentile(offset, 95):.1f} A 95th pct")

disp = pd.concat([disp] + added, ignore_index=True)
disp["particle"] = np.where(disp.subunit.str.match(r"^[ab]\d$"), "CP", "RP")
disp = disp.sort_values(["subunit", "residue"]).reset_index(drop=True)
disp.to_csv("PSM_displacement_resting_vs_ED2_Rpn1Nterm.csv", index=False)
for line in splice_report:
    print(line)


# ---------------------------------------------------------------- ChimeraX files
VALUE = {(r.subunit, r.residue): r.disp_global_A for r in disp.itertuples()}
geometry_chains = {c.id for c in MODEL[GEOMETRY]}
lines, n_value, n_total = [], 0, 0
for chain_id, (subunit, offset) in SUBUNIT_MAP[ENGAGED].items():
    if chain_id not in geometry_chains:
        continue
    for res in MODEL[GEOMETRY][chain_id]:
        if res.id[0] != " " or "CA" not in res:
            continue
        n_total += 1
        value = VALUE.get((subunit, res.id[1] + offset))
        if value is None:
            continue
        lines.append(f"\t/{chain_id}:{res.id[1]}\t{value:.2f}")
        n_value += 1

defattr = "proteasome_map_6MSE_displacement_Rpn1Nterm.defattr"
with open(defattr, "w") as fh:
    fh.write("attribute: displacement\nmatch mode: any\nrecipient: residues\n"
             + "\n".join(lines) + "\n")
print(f"{defattr}: {n_value} / {n_total} residues carry a value ({100 * n_value / n_total:.1f}%)")

splice_caveat = "\n".join(splice_caveat_lines)
splice_lines = "\n".join(
    f"#     {sub} (chain {[c for c, (s, _) in SUBUNIT_MAP[ENGAGED].items() if s == sub][0]}) "
    f"residues {runs(sorted(disp.query('subunit == @sub and source_pair.str.startswith(@FREE_RPN1)').residue))}"
    for sub in SPLICE)
with open("proteasome_map_6MSE_displacement_Rpn1Nterm.cxc", "w") as fh:
    fh.write(f"""# Ca displacement painted on the substrate-engaged 26S proteasome
# Geometry: {GEOMETRY} (state E_B) - the same particle, state and camera as the PK figure.
# Values: per-residue Ca displacement substrate-free -> substrate-engaged E_D2
#   ({ENGAGED}), transferred by chain/residue. {n_value} of {n_total} residues carry a
#   value; the rest are unmodelled in the substrate-free reference and take the
#   no-value grey.
#   Substrate-free reference: {FREE_MAIN} (human 26S resting state, 3.5 A) for every
#   residue except the segments below, which {FREE_MAIN} does not model and which are
#   referenced instead to {FREE_RPN1} (human substrate-free 26S, SA-like, 2.9 A):
{splice_lines}
#   Those segments are referenced to a DIFFERENT resting-state model from their
#   neighbours. The two depositions are independent, and where both model the same
#   subunit their displacements disagree by several A, so read a spliced segment as
#   "this region moves by about this much", not as a residue-level number
#   comparable to the residue next to it. Per-subunit disagreement:
{splice_caveat}
# Regenerate with: python psm_displacement_Rpn1Nterm.py

# --- 1. INITIALIZE & LOAD ---
close session
open {GEOMETRY}
hide
show cartoons
surface #1
hide pseudobonds
lighting flat
lighting soft
set bgColor white

# --- 2. REMOVE SUBSTRATE AND LIGANDS ---
delete /u,v
delete ligand
delete ions
delete solvent

# --- 3. DISPLACEMENT COLOURING (0-45 A, values clamped at 45) ---
open {defattr}
color byattribute r:displacement #1 palette {PALETTE} noValueColor #dfe6ea target as

# single-hue alternatives - swap in one of these for the line above
# color byattribute r:displacement #1 palette 0,#f8f3ed:11.25,#e3c7a5:22.5,#c29064:33.75,#8e572f:45,#432610 noValueColor #dfe6ea target as   # sepia
# color byattribute r:displacement #1 palette 0,#eff4fa:11.25,#acc8e3:22.5,#6893c1:33.75,#2f5b8c:45,#0a2342 noValueColor #dfe6ea target as   # navy

# --- 4. BASE TRANSPARENCY (same as the PK figure) ---
# A single-hue ramp carries its signal in lightness alone, and 85% transparency
# compresses exactly that channel. 40 keeps the pale core readable while the dark
# movers still read; use 0 (fully opaque) if the panel is printed small.
transparency #1 40 target cs

# alternatives
# transparency #1 0 target cs    # opaque - maximum gradient contrast
# transparency #1 85 target cs   # matches the PK panel exactly, washes the ramp out

# --- 5. VIEW ANGLE (identical to the PK figure) ---
view matrix camera {VIEW}

# --- 6. SAVE ---
save proteasome_map_6MSE_displacement_Rpn1Nterm.png width 2000 supersample 3 transparentBackground true
""")
print("wrote proteasome_map_6MSE_displacement_Rpn1Nterm.cxc")
