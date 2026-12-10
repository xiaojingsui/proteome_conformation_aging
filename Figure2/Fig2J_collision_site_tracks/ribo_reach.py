"""Ribosome-scale protease reachability by flood fill from bulk solvent.

Same algorithm as reachability_by_residue() in helpers/chaperone_lip_conformational_mapping.py:
  1. voxelise the particle, dilating every atom by its vdW radius + probe radius
  2. flood-fill the FREE space and keep only components touching the grid boundary
     (this is bulk solvent; interior cavities are discarded -- the whole point,
      and what distinguishes this from a rolling-probe SASA)
  3. a residue is reachable if any of its atoms has a bulk-solvent voxel within
     (vdW + probe) of its centre

Scaling changes only (no algorithmic change):
  - atoms are grouped by vdW radius and ONE scipy.ndimage.distance_transform_edt
    is run per radius group, instead of stamping one sphere per atom;
  - because that transform is probe-independent, a single pass yields the whole
    probe sweep: D = min_g (dist_to_nearest_group-g_centre - r_g), and the
    occupied set at any probe is simply D <= probe;
  - voxel-snapping of atom centres introduces an error bounded by
    tol = 0.5*grid*sqrt(3); every voxel and every atom whose test statistic
    falls inside that bracket is re-tested EXACTLY with a cKDTree / local
    sub-box query, so the result is identical to per-atom sphere stamping on
    the same grid.
"""
import numpy as np
from scipy import ndimage
from scipy.spatial import cKDTree

VDW = {'C': 1.7, 'N': 1.55, 'O': 1.52, 'S': 1.8, 'P': 1.8, 'MG': 1.73,
       'AL': 1.84, 'F': 1.47, 'ZN': 1.39, 'CA': 1.97, 'FE': 1.8}
DEFAULT_VDW = 1.7


def _boundary_labels(lab):
    return set(np.unique(np.concatenate([
        lab[0].ravel(), lab[-1].ravel(), lab[:, 0].ravel(),
        lab[:, -1].ravel(), lab[:, :, 0].ravel(), lab[:, :, -1].ravel()])))


def reachability(xyz, rad, keys, probes, grid=1.0, pad=None, exact=True,
                 verbose=False, return_diag=False):
    """xyz (n,3) float, rad (n,) vdW radii, keys list of hashables (one per atom).

    Returns {probe: {key: bool}} -- key reachable if ANY of its atoms is.
    """
    probes = sorted(probes)
    pmax = max(probes)
    if pad is None:
        pad = pmax + 8.0
    xyz = np.asarray(xyz, float)
    rad = np.asarray(rad, float)
    lo = xyz.min(0) - pad
    hi = xyz.max(0) + pad
    shape = tuple(np.ceil((hi - lo) / grid).astype(int) + 1)
    nvox = int(np.prod(shape))
    tol = 0.5 * grid * np.sqrt(3.0)

    # ---- one EDT per vdW radius group -> D = min_g (d_g - r_g)
    groups = sorted(set(np.round(rad, 4).tolist()))
    D = np.full(shape, np.inf, np.float32)
    trees = {}
    for rg in groups:
        sel = np.isclose(rad, rg)
        idx = np.round((xyz[sel] - lo) / grid).astype(int)
        np.clip(idx, 0, np.array(shape) - 1, out=idx)
        seeds = np.ones(shape, bool)
        seeds[idx[:, 0], idx[:, 1], idx[:, 2]] = False
        d = ndimage.distance_transform_edt(seeds, sampling=(grid, grid, grid))
        np.minimum(D, (d - rg).astype(np.float32), out=D)
        del seeds, d
        trees[rg] = cKDTree(xyz[sel])
    if verbose:
        print(f"  grid {shape} = {nvox/1e6:.1f}M voxels, {len(xyz)} atoms, "
              f"{len(groups)} radius groups")

    out = {}
    diag = {}
    for probe in probes:
        occ = D <= (probe - tol)                 # definitely occupied
        maybe = (~occ) & (D <= (probe + tol))    # borderline -> exact re-test
        if exact and maybe.any():
            vi = np.argwhere(maybe)
            vc = vi * grid + lo
            best = np.full(len(vc), np.inf)
            for rg, tr in trees.items():
                dd, _ = tr.query(vc, workers=-1)
                np.minimum(best, dd - rg, out=best)
            occ[vi[:, 0], vi[:, 1], vi[:, 2]] = best <= probe
            if verbose:
                print(f"  probe {probe}: {len(vc)} borderline voxels re-tested exactly")
        del maybe

        lab, nlab = ndimage.label(~occ)
        edge = _boundary_labels(lab)
        edge.discard(0)
        lut = np.zeros(nlab + 1, bool)
        if edge:
            lut[list(edge)] = True
        bulk = ndimage.binary_dilation(lut[lab], iterations=1)
        n_components = int(nlab)
        n_bulk_components = len(edge)
        del lab, occ, lut

        # distance from every voxel to the nearest bulk-solvent voxel
        db = ndimage.distance_transform_edt(~bulk, sampling=(grid, grid, grid))
        aidx = np.round((xyz - lo) / grid).astype(int)
        np.clip(aidx, 0, np.array(shape) - 1, out=aidx)
        dsnap = db[aidx[:, 0], aidx[:, 1], aidx[:, 2]]
        thr = rad + probe
        hit = dsnap <= (thr - tol)
        amb = (~hit) & (dsnap <= (thr + tol))
        if exact:
            for i in np.flatnonzero(amb):
                c = xyz[i]
                w = int(np.ceil(thr[i] / grid)) + 1
                i0 = np.maximum(aidx[i] - w, 0)
                i1 = np.minimum(aidx[i] + w, np.array(shape) - 1)
                sub = bulk[i0[0]:i1[0]+1, i0[1]:i1[1]+1, i0[2]:i1[2]+1]
                if not sub.any():
                    continue
                gx = (np.arange(i0[0], i1[0]+1) * grid + lo[0] - c[0]) ** 2
                gy = (np.arange(i0[1], i1[1]+1) * grid + lo[1] - c[1]) ** 2
                gz = (np.arange(i0[2], i1[2]+1) * grid + lo[2] - c[2]) ** 2
                dd = gx[:, None, None] + gy[None, :, None] + gz[None, None, :]
                hit[i] = bool((sub & (dd <= thr[i] ** 2)).any())
        else:
            hit |= amb
        del bulk, db

        res = {}
        for k, h in zip(keys, hit):
            if h:
                res[k] = True
            elif k not in res:
                res[k] = False
        out[probe] = res
        diag[probe] = dict(n_free_space_components=n_components,
                           n_bulk_connected_components=n_bulk_components,
                           n_interior_cavity_components=n_components - n_bulk_components,
                           grid_shape=shape, n_atoms=int(len(xyz)))
        if verbose:
            print(f"  probe {probe}: {n_components} free-space components, "
                  f"{n_bulk_components} touch the boundary (bulk), "
                  f"{n_components-n_bulk_components} interior cavities excluded")
    return (out, diag) if return_diag else out
