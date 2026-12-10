"""Protease-sized-probe reachability on the assembled human 80S (8QOI).

Three states per ribosomal-protein residue, at a given probe radius:
  surface              reachable from bulk solvent both alone and in the 80S
  occluded_by_assembly reachable alone, NOT reachable in the assembled 80S
  buried_in_fold       not reachable in either  -> carries no assembly information

Waters are stripped; rRNA and ions are part of the barrier.
Uses reachability_by_residue() from helpers/chaperone_lip_conformational_mapping.py (flood fill from the
grid boundary, so interior cavities are not counted as solvent).
"""
import numpy as np, pandas as pd
from Bio.PDB import MMCIFParser, Structure, Model, Chain

PROBES = [3.0, 5.0, 10.0]

def clean_model(model, keep_chains):
    """copy of `model` with waters removed, restricted to keep_chains"""
    m = Model.Model(0)
    for ch in model:
        if ch.id not in keep_chains:
            continue
        nc = Chain.Chain(ch.id)
        for res in ch:
            if res.get_resname().strip() in ('HOH', 'DOD'):
                continue
            nc.add(res.copy())
        m.add(nc)
    return m

def run(model, prot_chains, all_chains, probes=PROBES):
    offs_prot = {c: (c, 0) for c in prot_chains}
    m_all = clean_model(model, set(all_chains))
    out = {}
    for p in probes:
        out[('assembled', p)] = reachability_by_residue(m_all, offs_prot, probe=p)
    for c in prot_chains:                      # each subunit on its own
        m1 = clean_model(model, {c})
        for p in probes:
            out.setdefault(('isolated', p), {}).update(
                reachability_by_residue(m1, {c: (c, 0)}, probe=p))
    return out

def classify(out, probe):
    a, i = out[('assembled', probe)], out[('isolated', probe)]
    rows = []
    for key, iso in i.items():
        asm = a.get(key, False)
        if iso and asm:
            cl = 'surface'
        elif iso and not asm:
            cl = 'occluded_by_assembly'
        elif not iso and asm:
            cl = 'reachable_only_in_80S'      # shouldn't happen; flag if it does
        else:
            cl = 'buried_in_fold'
        rows.append(dict(chain=key[0], resnum=key[1], probe=probe,
                         reach_isolated=bool(iso), reach_assembled=bool(asm), state=cl))
    return pd.DataFrame(rows)
