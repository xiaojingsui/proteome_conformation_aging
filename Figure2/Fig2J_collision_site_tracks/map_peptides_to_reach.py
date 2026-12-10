"""Assign each worm ribosomal subunit to its human chain in 8QOI by sequence,
then place every quantified peptide on that chain and read off the
protease-probe reachability state of the residues it covers.

Assignment is by best local alignment of the subunit's longest peptides against
every protein chain of compatible length; the runner-up score is reported so a
weak or ambiguous assignment is visible rather than silent.
"""
import numpy as np, pandas as pd, re
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.Data.IUPACData import protein_letters_3to1

AA3 = {k.upper(): v for k, v in protein_letters_3to1.items()}

aln = PairwiseAligner()
aln.substitution_matrix = substitution_matrices.load('BLOSUM62')
aln.open_gap_score, aln.extend_gap_score, aln.mode = -11, -1, 'local'


def chain_sequences(model, prot_chains):
    seqs = {}
    for c in prot_chains:
        rs, nums = [], []
        for res in model[c]:
            aa = AA3.get(res.get_resname().strip())
            if aa is None:
                continue
            rs.append(aa); nums.append(res.id[1])
        seqs[c] = (''.join(rs), np.array(nums))
    return seqs


def core(pep):
    """'A.GFNLPNVTVEDQGK.N' -> 'GFNLPNVTVEDQGK'"""
    p = pep.strip()
    m = re.match(r'^[A-Z-]\.(.+)\.[A-Z-]$', p)
    return (m.group(1) if m else p).replace('.', '')


def assign_chain(pep_cores, seqs, target_len, n_probe=6):
    cand = [c for c, (s, _) in seqs.items() if 0.45 * target_len <= len(s) <= 2.2 * target_len]
    probes = sorted(pep_cores, key=len, reverse=True)[:n_probe]
    tot = {}
    for c in cand:
        s = seqs[c][0]
        tot[c] = sum(aln.score(p, s) / len(p) for p in probes)
    rank = sorted(tot.items(), key=lambda kv: -kv[1])
    if not rank:
        return None, np.nan, np.nan
    best = rank[0]
    second = rank[1][1] if len(rank) > 1 else np.nan
    return best[0], best[1] / max(len(probes), 1), (second / max(len(probes), 1)
                                                    if second == second else np.nan)


def place_peptide(pcore, chain_seq, chain_nums):
    """best local alignment -> (human resnums covered, % identity over aligned block)"""
    try:
        a = aln.align(pcore, chain_seq)[0]
    except Exception:
        return np.array([], int), np.nan
    qs, ts = a.aligned
    nums, nid, ntot = [], 0, 0
    for (q0, q1), (t0, t1) in zip(qs, ts):
        nums.extend(chain_nums[t0:t1])
        nid += sum(1 for k in range(q1 - q0) if pcore[q0 + k] == chain_seq[t0 + k])
        ntot += q1 - q0
    return np.array(nums, int), (100 * nid / ntot if ntot else np.nan)
