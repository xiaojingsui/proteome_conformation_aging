import numpy as np
import pandas as pd

VDW = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80, "MG": 1.73,
       "AL": 1.84, "F": 1.47, "ZN": 1.39, "CA": 1.97, "FE": 1.80}
COLORS = {"less_accessible": "#764394", "more_accessible": "#00aeef",
          "not_significant": "#b0b0b0", "not_covered": "#e0e1e1",
          "domain_bar": "#b9b8b8"}
DEFAULT_PROBE = 10.0
PERMISSIVE_PROBE = 5.0
GRID_SPACING = 1.6
PK_FACTS = ("proteinase K: 31 kDa, 279 aa, Rg 16.6 A, Ser224 9.4 A below "
            "surface, cleft 2.4-4.1 A wide (PDB 1IC6)")


def verify_numbering(model, chain_to_acc, seqs, max_offset=30):
    """Find the author->UniProt numbering offset for each chain.

    model: Bio.PDB Model. chain_to_acc: {auth_chain_id: name_into_seqs}.
    seqs: {name: sequence string}. Returns {chain: (name, offset, pct_match)}.
    Nonzero offsets are common and MUST be applied before any mapping.
    """
    from Bio.Data.IUPACData import protein_letters_3to1 as p31
    out = {}
    for ch, name in chain_to_acc.items():
        s = seqs[name]
        obs = [(r.id[1], p31.get(r.get_resname().capitalize(), "X"))
               for r in model[ch] if r.id[0] == " "]
        if not obs:
            continue
        best = (0, -1)
        for off in range(-max_offset, max_offset + 1):
            ok = sum(1 for i, a in obs
                     if 1 <= i + off <= len(s) and s[i + off - 1] == a)
            if ok > best[1]:
                best = (off, ok)
        out[ch] = (name, best[0], round(100.0 * best[1] / len(obs), 1))
    return out


def reachability_by_residue(model, chain_offsets, probe=None, grid=None):
    """Which residues can a probe of radius `probe` reach FROM BULK SOLVENT?

    Voxelises the particle, flood-fills the free space connected to the grid
    boundary, and marks a residue reachable if any of its atoms touches that
    connected region. This is NOT SASA: a rolling probe enters interior
    cavities, a flood fill does not.

    chain_offsets: {auth_chain_id: (name, offset)} from verify_numbering.
    Returns {(name, uniprot_resnum): bool}.
    """
    from scipy import ndimage
    if probe is None:
        probe = DEFAULT_PROBE
    if grid is None:
        grid = GRID_SPACING
    atoms = []
    for ch in model:
        if ch.id not in chain_offsets:
            continue
        name, off = chain_offsets[ch.id][0], chain_offsets[ch.id][1]
        for r in ch:
            if r.id[0] != " ":
                continue
            for a in r:
                atoms.append((a.coord, VDW.get(a.element.upper(), 1.7),
                              name, r.id[1] + off))
    if not atoms:
        raise ValueError("no atoms selected; check chain_offsets keys")
    xyz = np.array([a[0] for a in atoms])
    rad = np.array([a[1] for a in atoms])
    lo = xyz.min(0) - (probe + 8)
    hi = xyz.max(0) + (probe + 8)
    shape = np.ceil((hi - lo) / grid).astype(int) + 1
    occ = np.zeros(shape, bool)
    rmax = rad + probe
    for c, rr in zip(xyz, rmax):
        i0 = np.maximum(np.floor((c - rr - lo) / grid).astype(int), 0)
        i1 = np.minimum(np.ceil((c + rr - lo) / grid).astype(int), shape - 1)
        gx = (np.arange(i0[0], i1[0] + 1) * grid + lo[0] - c[0]) ** 2
        gy = (np.arange(i0[1], i1[1] + 1) * grid + lo[1] - c[1]) ** 2
        gz = (np.arange(i0[2], i1[2] + 1) * grid + lo[2] - c[2]) ** 2
        d2 = gx[:, None, None] + gy[None, :, None] + gz[None, None, :]
        occ[i0[0]:i1[0] + 1, i0[1]:i1[1] + 1, i0[2]:i1[2] + 1] |= d2 <= rr * rr
    lab, _ = ndimage.label(~occ)
    edge = set(np.unique(np.concatenate([
        lab[0].ravel(), lab[-1].ravel(), lab[:, 0].ravel(),
        lab[:, -1].ravel(), lab[:, :, 0].ravel(), lab[:, :, -1].ravel()])))
    edge.discard(0)
    bulk = ndimage.binary_dilation(np.isin(lab, list(edge)), iterations=1)
    out = {}
    for c, rr, name, i in atoms:
        idx = np.round((c - lo) / grid).astype(int)
        w = int(np.ceil((rr + probe) / grid))
        i0 = np.maximum(idx - w, 0)
        i1 = np.minimum(idx + w, np.array(shape) - 1)
        sub = bulk[i0[0]:i1[0] + 1, i0[1]:i1[1] + 1, i0[2]:i1[2] + 1]
        hit = False
        if sub.any():
            gx = (np.arange(i0[0], i1[0] + 1) * grid + lo[0] - c[0]) ** 2
            gy = (np.arange(i0[1], i1[1] + 1) * grid + lo[1] - c[1]) ** 2
            gz = (np.arange(i0[2], i1[2] + 1) * grid + lo[2] - c[2]) ** 2
            dd = gx[:, None, None] + gy[None, :, None] + gz[None, None, :]
            hit = bool((sub & (dd <= (rr + probe) ** 2)).any())
        out[(name, i)] = out.get((name, i), False) or hit
    return out


def probe_sweep(model_open, model_closed, chain_offsets_open,
                chain_offsets_closed, probes=None, site_lut=None):
    """Reachability open vs closed across probe radii. Report this sweep:
    a conclusion that holds from 3 to 10 A does not rest on the probe choice.

    site_lut: optional {(name, resnum): site_class} to break the result down
    by functional-site class. Returns a tidy DataFrame.
    """
    if probes is None:
        probes = (3.0, 5.0, 10.0)
    rows = []
    for p in probes:
        ro = reachability_by_residue(model_open, chain_offsets_open, probe=p)
        rc = reachability_by_residue(model_closed, chain_offsets_closed, probe=p)
        common = set(ro) & set(rc)
        if site_lut is None:
            rows.append(dict(probe_A=p, site="all", n=len(common),
                             reach_open=np.mean([ro[k] for k in common]),
                             reach_closed=np.mean([rc[k] for k in common])))
        else:
            by = {}
            for k in common:
                by.setdefault(site_lut.get(k, "none"), []).append(k)
            for s, ks in by.items():
                rows.append(dict(probe_A=p, site=s, n=len(ks),
                                 reach_open=np.mean([ro[k] for k in ks]),
                                 reach_closed=np.mean([rc[k] for k in ks])))
    return pd.DataFrame(rows).round(3)


def transfer_sites(sites, seqs_from, seqs_to, subunit_pairs,
                   open_gap=-11, extend_gap=-1):
    """Transfer curated residue-level sites between orthologues.

    sites: DataFrame with columns subunit, residue, site_class (source numbering).
    subunit_pairs: {source_subunit: target_subunit}.
    Returns DataFrame with target coordinates plus an `identical_aa` flag.
    Validate: 80-90% identical_aa is expected for genuinely conserved sites;
    much lower suggests a misaligned or non-orthologous pairing.
    """
    from Bio import Align
    al = Align.PairwiseAligner(
        open_gap_score=open_gap, extend_gap_score=extend_gap,
        substitution_matrix=Align.substitution_matrices.load("BLOSUM62"))
    maps = {}
    for src, tgt in subunit_pairs.items():
        a = al.align(seqs_from[src], seqs_to[tgt])[0]
        m = {}
        for (s0, s1), (t0, t1) in zip(*a.aligned):
            for k in range(s1 - s0):
                m[s0 + k + 1] = t0 + k + 1
        maps[src] = m
    rows = []
    for _, r in sites.iterrows():
        src = r["subunit"]
        if src not in subunit_pairs:
            continue
        tgt = subunit_pairs[src]
        i = int(r["residue"])
        j = maps[src].get(i)
        aa_s = seqs_from[src][i - 1]
        aa_t = seqs_to[tgt][j - 1] if j else None
        rows.append(dict(source_subunit=src, source_residue=i, source_aa=aa_s,
                         target_subunit=tgt, target_residue=j, target_aa=aa_t,
                         identical_aa=(aa_s == aa_t) if j else False,
                         site_class=r["site_class"]))
    return pd.DataFrame(rows)


def closure_displacement(model_open, model_closed, chain_pairs,
                         chain_offsets_open, chain_offsets_closed,
                         static_residues, min_anchor=50):
    """Per-residue Ca displacement on closure.

    Superposes on `static_residues` (the immobile domain, e.g. equatorial) so
    displacement is relative to the static base, not the particle centre.
    chain_pairs: [(open_chain, closed_chain), ...] for the same subunit.
    static_residues: {name: set(resnums)}.
    Returns DataFrame subunit, residue, displacement_A, anchor_rmsd_A.
    """
    from Bio.PDB import Superimposer
    def cas(model, ch, offsets):
        name, off = offsets[ch][0], offsets[ch][1]
        return name, {r.id[1] + off: r["CA"] for r in model[ch]
                      if r.id[0] == " " and "CA" in r}
    rows = []
    for oc, cc in chain_pairs:
        name, A = cas(model_open, oc, chain_offsets_open)
        _, B = cas(model_closed, cc, chain_offsets_closed)
        shared = sorted(set(A) & set(B))
        anchor = [i for i in shared if i in static_residues.get(name, set())]
        if len(anchor) < min_anchor:
            continue
        si = Superimposer()
        si.set_atoms([B[i] for i in anchor], [A[i] for i in anchor])
        moved = [A[i] for i in shared]
        si.apply(moved)
        for i, a in zip(shared, moved):
            rows.append(dict(subunit=name, residue=i,
                             displacement_A=float(np.linalg.norm(a.coord - B[i].coord)),
                             anchor_rmsd_A=float(si.rms)))
    df = pd.DataFrame(rows)
    if len(df):
        df = (df.groupby(["subunit", "residue"], as_index=False)
                .agg(displacement_A=("displacement_A", "mean"),
                     anchor_rmsd_A=("anchor_rmsd_A", "mean")))
    return df


def closure_interface(model_open, model_closed, chain_offsets_open,
                      chain_offsets_closed, min_open_dist=6.0,
                      min_delta_bsa=20.0):
    """Residues that form a GENUINELY NEW inter-chain interface on closure.

    Requires BOTH (see chaperone_lip_conformational_mapping.md):
      - > min_open_dist from EVERY other chain when open (overall minimum,
        never evaluated per ring/relation - that is the classic error)
      - buries > min_delta_bsa A^2 more surface against neighbours when closed

    Buried surface is paired PER CHAIN (isolated-chain SASA minus the same
    chain's SASA in the assembly) before averaging over symmetry copies;
    averaging the two sides independently gives nonsense (negative burial).

    Sanity check the output: if median min_dist_open_A is ~2 A the criterion
    is selecting pre-existing contacts, not new ones.
    """
    from Bio.PDB import NeighborSearch
    from Bio.PDB.SASA import ShrakeRupley
    import copy

    def min_other_chain_dist(model, offsets):
        chains = [ch for ch in model if ch.id in offsets]
        allat = [(a, ch.id) for ch in chains for r in ch
                 if r.id[0] == " " for a in r]
        ns = NeighborSearch([a for a, _ in allat])
        owner = {id(a): c for a, c in allat}
        out = {}
        for ch in chains:
            name, off = offsets[ch.id][0], offsets[ch.id][1]
            for r in ch:
                if r.id[0] != " ":
                    continue
                best = np.inf
                for a in r:
                    for b in ns.search(a.coord, 20.0):
                        if owner[id(b)] == ch.id:
                            continue
                        d = float(np.linalg.norm(a.coord - b.coord))
                        if d < best:
                            best = d
                k = (name, r.id[1] + off)
                out[k] = min(out.get(k, np.inf), best)
        return out

    def buried(model, offsets):
        sr = ShrakeRupley(probe_radius=1.4, n_points=200)
        whole = copy.deepcopy(model)
        for ch in list(whole):
            for r in list(ch):
                if r.id[0] != " ":
                    ch.detach_child(r.id)
        sr.compute(whole, level="R")
        cx = {}
        for ch in whole:
            if ch.id not in offsets:
                continue
            name, off = offsets[ch.id][0], offsets[ch.id][1]
            for r in ch:
                cx[(name, r.id[1] + off, ch.id)] = r.sasa
        out = {}
        for ch in model:
            if ch.id not in offsets:
                continue
            name, off = offsets[ch.id][0], offsets[ch.id][1]
            iso = copy.deepcopy(ch)
            for r in list(iso):
                if r.id[0] != " ":
                    iso.detach_child(r.id)
            sr.compute(iso, level="R")
            for r in iso:
                key3 = (name, r.id[1] + off, ch.id)
                if key3 in cx:
                    out.setdefault((name, r.id[1] + off), []).append(
                        max(0.0, r.sasa - cx[key3]))
        return {k: float(np.mean(v)) for k, v in out.items()}

    do = min_other_chain_dist(model_open, chain_offsets_open)
    dc = min_other_chain_dist(model_closed, chain_offsets_closed)
    bo = buried(model_open, chain_offsets_open)
    bc = buried(model_closed, chain_offsets_closed)
    keys = set(do) & set(dc) & set(bo) & set(bc)
    rows = []
    for k in sorted(keys):
        rows.append(dict(subunit=k[0], residue=k[1],
                         min_dist_open_A=do[k], min_dist_closed_A=dc[k],
                         buried_open_A2=bo[k], buried_closed_A2=bc[k],
                         delta_buried_A2=bc[k] - bo[k]))
    df = pd.DataFrame(rows)
    df["new_interface"] = ((df.min_dist_open_A > min_open_dist) &
                           (df.delta_buried_A2 > min_delta_bsa))
    return df.reset_index(drop=True)


def positional_permutation(foreground, metric_arrays, n=20000, seed=0,
                           min_covered=3, tail="two-sided"):
    """Permutation test against length- and subunit-matched random windows.

    foreground: DataFrame with subunit, start, end (one row per changed peptide).
    metric_arrays: {subunit: 1-indexed float array, np.nan where uncovered}.
    Preserves peptide length and subunit composition, which a two-group
    Mann-Whitney against all detected peptides does not. Run both.

    tail: "two-sided" (default) doubles the upper-tail probability; the
    structural hypotheses here are directional in principle but the observed
    effect can fall either side of the null, so two-sided is the honest
    default. Pass "greater" for a one-sided test.

    Returns dict with observed, null_mean, null_ci95, p_perm, n_foreground.
    """
    rng = np.random.default_rng(seed)
    obs_vals, pools = [], []
    for _, r in foreground.iterrows():
        v = metric_arrays.get(r["subunit"])
        if v is None:
            continue
        L = int(r["end"]) - int(r["start"])
        seg = v[int(r["start"]):int(r["end"]) + 1]
        if np.isfinite(seg).sum() < min_covered:
            continue
        obs_vals.append(float(np.nanmean(seg)))
        cs = np.concatenate([[0], np.nan_to_num(v[1:], nan=0.0).cumsum()])
        cn = np.concatenate([[0], np.isfinite(v[1:]).cumsum()])
        starts = np.arange(1, len(v) - 1 - L + 1)
        if len(starts) < 1:
            continue
        s = cs[starts + L] - cs[starts - 1]
        k = cn[starts + L] - cn[starts - 1]
        ok = k >= min_covered
        pools.append((s[ok] / np.maximum(k[ok], 1)))
    if not obs_vals or not pools:
        return dict(observed=np.nan, null_mean=np.nan, null_ci95=(np.nan, np.nan),
                    p_perm=np.nan, n_foreground=0)
    observed = float(np.mean(obs_vals))
    draws = np.empty(n)
    for it in range(n):
        draws[it] = np.mean([p[rng.integers(len(p))] for p in pools if len(p)])
    p_up = float((draws >= observed).mean())
    if tail == "two-sided":
        p = min(1.0, 2.0 * min(p_up, float((draws <= observed).mean())))
    elif tail == "greater":
        p = p_up
    else:
        raise ValueError("tail must be 'two-sided' or 'greater'")
    return dict(observed=round(observed, 4),
                null_mean=round(float(draws.mean()), 4),
                null_ci95=(round(float(np.percentile(draws, 2.5)), 4),
                           round(float(np.percentile(draws, 97.5)), 4)),
                p_perm=round(p, 4), tail=tail,
                n_foreground=len(obs_vals))


def site_track_panel(subunits, lengths, peptides, sites, domains,
                     tracks=None, out_png="panel.png", out_svg=None,
                     covered=None, significant=None, figsize=None):
    """Multi-subunit site-track panel: protection strip, site tracks, domain bar.

    subunits: ordered list of subunit names to show (omit unchanged ones).
    lengths: {subunit: sequence length}.
    peptides: DataFrame subunit, start, end, value (significant peptides only).
    sites: DataFrame subunit, residue, track (long form).
    domains: {subunit: [(label, start, end), ...]}.
    tracks: ordered list, or {subunit: [tracks]} to hide a track on subunits
            where that partner does not bind.
    covered / significant: {subunit: set(resnums)} for the two grey levels.
    Returns the Figure.
    """
    import matplotlib as mpl
    import matplotlib.pyplot as plt
    if tracks is None:
        tracks = sorted(sites["track"].unique())
    covered = covered or {}
    significant = significant or {}
    nb = len(subunits)
    if figsize is None:
        figsize = (7.2, 1.4 * nb + 1.0)
    fig = plt.figure(figsize=figsize, dpi=300)
    mpl.rcParams["svg.fonttype"] = "none"
    Lm, Rm = 0.150, 0.828
    blockh = (0.90 - 0.02 * nb) / nb
    top = 0.94
    for i, g in enumerate(subunits):
        tks = tracks[g] if isinstance(tracks, dict) else list(tracks)
        y0 = top - (i + 1) * blockh - i * 0.012
        Lp = lengths[g]
        axP = fig.add_axes([Lm, y0 + 0.70 * blockh, Rm - Lm, 0.28 * blockh])
        axI = fig.add_axes([Lm, y0 + 0.16 * blockh, Rm - Lm, 0.52 * blockh])
        axD = fig.add_axes([Lm, y0 + 0.02 * blockh, Rm - Lm, 0.11 * blockh])
        axP.axhline(0, color="0.4", lw=0.5, zorder=2)
        pg = peptides[peptides["subunit"] == g]
        for _, r in pg.iterrows():
            col = (COLORS["less_accessible"] if r["value"] > 0
                   else COLORS["more_accessible"])
            axP.fill_between([r["start"] - 0.5, r["end"] + 0.5], 0,
                             [r["value"]] * 2, color=col, lw=0, zorder=3)
        for yv in (1, -1):
            axP.axhline(yv, color="0.55", lw=0.6, ls=(0, (3, 2)), zorder=4)
        axP.set_xlim(1, Lp)
        axP.set_ylim(-1.8, 1.8)
        axP.set_yticks([-1, 0, 1])
        axP.set_xticks([])
        for s_ in ("top", "right", "bottom"):
            axP.spines[s_].set_visible(False)
        axP.tick_params(axis="y", labelsize=5.6, pad=1, length=2)
        sg = sites[sites["subunit"] == g]
        for j, tr in enumerate(tks):
            yv = len(tks) - 1 - j
            sel = sg[sg["track"] == tr]
            if not len(sel):
                axI.add_patch(mpl.patches.Rectangle(
                    (1, yv + 0.12), Lp - 1, 0.76, facecolor="none",
                    edgecolor="#efefef", lw=0.3, zorder=1))
                continue
            for w in sel["residue"].astype(int):
                col, z = COLORS["not_covered"], 3
                if w in covered.get(g, set()):
                    col, z = COLORS["not_significant"], 4
                for _, r in pg.iterrows():
                    if r["start"] <= w <= r["end"]:
                        col = (COLORS["less_accessible"] if r["value"] > 0
                               else COLORS["more_accessible"])
                        z = 6
                axI.add_patch(mpl.patches.Rectangle(
                    (w - 1.6, yv + 0.12), 3.2, 0.76, facecolor=col, lw=0, zorder=z))
        axI.set_xlim(1, Lp)
        axI.set_ylim(0, len(tks))
        axI.set_xticks([])
        axI.set_yticks([len(tks) - 1 - j + 0.5 for j in range(len(tks))])
        axI.set_yticklabels(tks, fontsize=5.6)
        axI.tick_params(axis="y", length=0, pad=1)
        for s_ in ("top", "right", "bottom", "left"):
            axI.spines[s_].set_visible(False)
        for lab, a, b in domains.get(g, []):
            axD.add_patch(mpl.patches.Rectangle(
                (a, 0.18), b - a, 0.64, facecolor=COLORS["domain_bar"],
                edgecolor="white", lw=0.4, zorder=3))
            if b - a > 45:
                axD.text((a + b) / 2, 0.50, lab, fontsize=5.6, ha="center",
                         va="center", color="white", zorder=4)
            elif b - a > 18:
                axD.text((a + b) / 2, 0.50, lab, fontsize=4.2, ha="center",
                         va="center", color="white", zorder=4)
        axD.set_xlim(1, Lp)
        axD.set_ylim(0, 1)
        axD.set_yticks([])
        axD.set_xticks([1] + list(range(100, Lp, 100)) + [Lp])
        axD.tick_params(axis="x", labelsize=5.4, pad=1, length=2)
        for s_ in ("top", "right", "left"):
            axD.spines[s_].set_visible(False)
        fig.text(0.010, y0 + 0.98 * blockh, g, fontsize=7.8,
                 fontweight="bold", va="top", ha="left")
    handles = [
        mpl.patches.Patch(facecolor=COLORS["less_accessible"],
                          label="less protease-accessible"),
        mpl.patches.Patch(facecolor=COLORS["more_accessible"],
                          label="more protease-accessible"),
        mpl.patches.Patch(facecolor=COLORS["not_significant"],
                          label="not significant"),
        mpl.patches.Patch(facecolor=COLORS["not_covered"],
                          label="not covered by any peptide")]
    fig.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.075, 0.005),
               ncol=4, fontsize=5.8, frameon=False, handlelength=1.1,
               handleheight=0.9, columnspacing=1.3)
    fig.savefig(out_png, dpi=300, transparent=True)
    if out_svg:
        fig.savefig(out_svg, format="svg", transparent=True)
    return fig
