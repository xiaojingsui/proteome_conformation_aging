# chaperone_lip_conformational_mapping.py

Functions for mapping limited-proteolysis (LiP-MS) accessibility changes onto the conformational states of a multi-subunit complex (TRiC/CCT, HSP90, the 26S proteasome, the ribosome). The module computes which residues a protease-sized probe can reach from bulk solvent in two conformational states, transfers curated functional sites to an orthologue by pairwise alignment, measures per-residue Cα displacement between states, and tests peptide sets against position-matched random windows.

Requires biopython, scipy, numpy, pandas and matplotlib.

## Reachability instead of SASA

A rolling-probe solvent-accessible surface area (1.4 Å probe) enters internal cavities and reports, for example, the client-contact residues inside a closed chaperonin chamber as solvent-exposed. Protease accessibility depends on whether a body the size of the enzyme can reach a residue *from bulk solvent*. `reachability_by_residue()` therefore uses a large probe together with a connectivity test: the structure is voxelised, free space is flood-filled from the grid boundary, and a residue is reachable when any of its atoms touches the bulk-connected region.

## Probe radius

The probe is calibrated to proteinase K (PDB 1IC6, 0.98 Å): 31 kDa, 279 residues, radius of gyration 16.6 Å; the catalytic Ser224 lies 9.4 Å below the surface in a cleft 2.4–4.1 Å wide.

- **10 Å** — default; approximates the approach corridor of a 31 kDa protease. Only about 25 % of the residues of an open TRiC 16-mer are reachable at this radius.
- **5 Å** — permissive lower bound: a residue that a 5 Å probe cannot reach is not reachable by the enzyme.
- `probe_sweep()` reports reachability across probe radii, so that conclusions can be checked for robustness to this choice.

A rigid probe on a static model captures neither breathing motions nor the 8–10 residues of extended backbone that the proteinase K cleft requires; reachability is therefore a lower bound on protease access.

## Workflow

1. **Structure pairs and numbering.** `verify_numbering()` finds the author → UniProt numbering offset of every chain; non-zero offsets are common and are applied before any mapping. Modelled coverage is checked before a pair is used (an open-state deposition can lack whole domains), and chains that are not part of the complex in both states (nanobodies, clients) are excluded.
2. **Reachability in both states.** `reachability_by_residue()` at 10 Å on each member of the pair. Each residue is classified as reachable in the closed state, occluded on closure, or inaccessible in both states. Only the second class reports on the conformational change; the third is constitutively buried and carries no state information.
3. **Site transfer.** `transfer_sites()` transfers curated residue-level sites between orthologues by BLOSUM62 pairwise alignment per subunit and reports the fraction of identical residues (80–90 % is expected for conserved sites).
4. **Readability of each site class.** Open- and closed-state reachability is reported per site class. Two situations make a site structurally unreadable by LiP-MS, which is different from "unchanged": sites buried in both states (TRiC nucleotide pocket: 0.15 open, 0.11 closed), and sites whose occupancy is anticorrelated with access (TRiC substrate contacts: 0.87 open, 0.03 closed — the substrate binds stably only once the chamber closes, and closure removes protease access).
5. **Closure motion.** `closure_displacement()` superposes the open and closed conformers of each subunit on its own static (equatorial) domain, so that displacement is measured relative to the immobile base.
6. **New interfaces on closure.** `closure_interface()`; see the criterion below.
7. **Statistics.** `positional_permutation()` compares a peptide set with length- and subunit-matched random windows drawn from the same subunits (two-sided P by default).
8. **Panel.** `site_track_panel()` draws the multi-subunit site-track panel.

## Closure-interface criterion

A residue is counted as forming a new interface on closure only if both conditions hold, evaluated on its minimum distance to *any* other chain:

- more than 6 Å from every other chain in the open state (not in contact), and
- more than 20 Å² of additional surface buried in the closed state.

Each subunit occurs twice in a double-ring particle; the per-residue distance is the minimum over the two copies, so that a residue counts as "not in contact when open" only if both copies are clear. Evaluating intra-ring and inter-ring contacts separately, or keeping only one copy, selects residues that are already in contact in the open state. On TRiC the criterion yields 10 residues, all apical (median approach 9.8 → 3.4 Å, 46 Å² newly buried). The set is small by construction and serves as a structural annotation, not as the basis of an enrichment test.

## Conventions

- Colours: purple `#764394` = less protease-accessible; cyan `#00aeef` = more accessible; grey = detected, not significant; pale grey = not covered by any peptide. Colour encodes the measurement (accessibility).
- Only subunits with significant changes are drawn, and a site track is shown only on subunits where the corresponding partner binds.
- Denominators differ between tracks (an alignment-transferred pocket can have 44 residues per subunit, a curated client interface 1–35) and are not comparable across tracks.
- A semi-tryptic peptide marks a new proteinase K cleavage site; altered cleavage at an existing site gives fully tryptic peptides.

## Controls

- A second complex from the same experiment distinguishes a complex-specific effect from a global offset (the median protection of TRiC peptides, +0.29, was matched by the ribosome, +0.35); the global median is subtracted before a protein-specific effect is interpreted.
- Abundance and solubility separate conformational change from sequestration.

## Functions

`reachability_by_residue`, `probe_sweep`, `verify_numbering`, `transfer_sites`, `closure_displacement`, `closure_interface`, `positional_permutation`, `site_track_panel`.
