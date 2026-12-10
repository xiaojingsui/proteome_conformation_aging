# ribosome_collision_occlusion.py

Functions that compute, from collided-disome cryo-EM coordinates, which ribosomal-protein residues become occluded to a protease-sized probe when two ribosomes collide (the collision-occluded track of Fig 2J), together with the buried-surface interface, and that transfer these residues to another species for LiP-MS peptide annotation.

Functions: `disome_load`, `assign_disome_roles`, `disome_interface`, `disome_occlusion`, `disome_tracks`, `transfer_residues`, `atom_sasa`, `probe_reach_fraction`. Requires `gemmi`, `scipy` and `biopython`.

## Definitions

**Collision-occluded.** A residue is occluded on collision if it is reachable from bulk solvent by a **10 Å probe** (the size of proteinase K) in the isolated 80S but **not** in the disome. Reachability is the fraction of probe-centre positions on the expanded sphere of an atom that fall in free grid space flood-filled from the box boundary (2 Å lattice). This definition corresponds to what LiP-MS measures — loss of protease access — and includes the steric shadow beyond direct contact.

**Collision interface.** ΔSASA > 1 Å² between the isolated 80S and the disome, Shrake–Rupley, 1.4 Å probe (PDBePISA convention), sub-classified as core, rim or support by relative accessible surface area < 0.25 (Levy 2010, J Mol Biol 403:660).

**Nested sets.** The occluded set contains most interface residues. Interface residues that are *not* occluded fall into two classes, reported in `probe_class`:

- **A** — already unreachable by a 10 Å probe in the isolated 80S (Levy support residues, median rASA ≈ 0.07); there is no protease-scale access to lose.
- **C** — contact rim, still reachable in the disome.

(**B** = interface and occluded, about 65 % of interface residues.)

Only ribosomal atoms are used: tRNA, mRNA, the nascent chain, eRF1/ABCE1 and the collision sensors (ZAK, EDF1) are excluded by entity-description keyword (`NONRIBO_KEYWORDS`), so the tracks are intrinsic to the ribosome. Sensor contacts (≤ 4.5 Å between heavy atoms) form a separate track.

## Workflow

```python
# 1. coordinates (RCSB mmCIF, gz accepted). Rabbit 6HCM + 6HCQ are the two halves of one disome,
#    deposited separately in a shared frame, and are passed together as one model.
S = disome_load("9RPV.cif.gz")                          # human, ZAK-bound, 2.35 A
S_rab = disome_load(["6HCM.cif.gz", "6HCQ.cif.gz"])     # rabbit, 6.8 A
# roles 'A'/'B' are assigned by 2-means on chain centroids; the two 18S rRNAs must fall on different
# copies (seed_roles={"S2": "A", "S3": "B"} pins them). Which copy is the stalled (leading) and which
# the collided (trailing) ribosome follows from the entity descriptions of the deposition.

# 2. per-residue tracks, both copies (about 2 min per model, 1.4 GB RAM)
T = disome_tracks(S)              # interface, dSASA, levy_class, reach_iso, reach_dis, occluded, probe_class
occ = T[T.occluded & (T.ptype == "protein")]

# 3. union across models. Residue-level agreement between depositions is low (Jaccard 0.10-0.12 for
#    the interface, 0.25-0.34 for occlusion) because the two ribosomes sit at a different rotational
#    register in each map; the union is used and the number of supporting models is kept per residue.

# 4. transfer to the target species per subunit (structure sequence -> orthologue)
m = transfer_residues(human_seq, worm_seq, occ_human_residues)   # {human_res: worm_res}
```

The tracks are drawn with `lip_site_track_panel.grid_block` (one lane per subunit; the gutter shows the number of track residues inside a ≥ 2-fold peptide over the number of mapped track residues).

## Numbering

- `label_seq_id` (entity_poly frame) is used throughout. For the human depositions this equals UniProt numbering; in 7QVP and 9RPV a few chains have `auth_seq_id` offsets (for example −74).
- The rabbit chains of 6HCM/6HCQ carry legacy names (for example "40S ribosomal protein S3a" = eS1); they are mapped to human by pairwise alignment against the matching human chain, and then to the target species.
- eS26 is absent from 7QVP; its reference sequence is taken from 9RPV.

## Ranking of interface proteins

Buried surface and functional importance in collision sensing differ: RACK1 buries the most surface (about 500 Å²) and is the sensor platform, whereas uS10 and eS10 bury little but carry the ZNF598 acceptor lysines (uS10 K4/K8, eS10 K138/K139). The ranking table therefore lists each component separately: recurrence across models, buried surface area, roles contacted, ubiquitination acceptor, genetic requirement and sensor docking. ZNF598 has no deposited disome-bound structure and is not represented.

## Probe sensitivity

A 5 Å probe gives a superset of the occluded residues; every residue that is occluded at 5 Å but not at 10 Å is already unreachable by a 10 Å probe in the monosome. The 10 Å result is the primary one and the 5 Å result a check.

## Caveats

A rigid probe on a static model gives a lower bound on protease access (no breathing motions, and no requirement for the 8–10 residues of extended backbone that the protease cleft needs). 9RPV is a ZAK-bound register. The tracks show the presence and identity of collision residues, not an enrichment of age-altered peptides among them.
