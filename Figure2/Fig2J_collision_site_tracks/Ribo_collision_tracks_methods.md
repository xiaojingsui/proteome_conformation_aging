# Collided-ribosome interface: protein ranking and the two peptide-level annotation tracks

File names below refer to the tables of this analysis. The tables used to draw panel 2J are in
`inputs/`; the other tables are not included in this repository.

## 1. Which proteins form the collided-ribosome interface

Contacts were taken from every atomic-model collided disome available and were then recomputed
independently from coordinates (Section 2) rather than read off the papers.

| interface | stalled (leading) 80S contributes | collided (trailing) 80S contributes | structures |
|---|---|---|---|
| head-to-head ("interface 2") | RACK1 | uS3, uS10, eS10, 18S h37-h38 | 6HCM/6HCQ, 7QVP, 9RPV, 6I7O |
| mRNA channel exit-to-entry ("interface 1") | eS1, uS11, eS26, eS28 | uS4, 18S h16 | 6HCM/6HCQ, 7QVP, 9RPV, 6I7O |
| 40S-60S contact | 28S ES31a, eL8 | 18S ES6a, eS4 | 7QVP, 9RPV (absent in yeast) |
| ES6c / ES7 contact | eS27, 18S ES7 | 18S ES6c | 7QVP, 9RPV |

Sources: Juszkiewicz 2018 (10.1016/j.molcel.2018.08.037); Ikeuchi 2019 (10.15252/embj.2018100276);
Sinha 2020 (10.7554/eLife.58828); Narita 2022 (10.1038/s41467-022-34097-9);
Huso 2026 (10.1038/s41586-025-09772-8).

### Ranking

`Ribo_collision_interface_ranking.csv` scores each protein on five components, each shown separately:

* **recurrence** - number of the three disome models in which the protein contributes >=1 interface residue (0-3)
* **buried surface** - largest per-model buried surface area it contributes, capped at 500 A^2
* **both roles** - whether it is an interface protein as the stalled copy, the collided copy, or both
* **ubiquitination acceptor** (weight 1.5) - a validated ZNF598/Hel2 (or RACK1-dependent) target lysine
* **genetic requirement** (weight 1.5) - loss of function disrupts collision sensing or RQC
* **sensor docking** (weight 1.0) - a described binding site for ZAK, EDF1 or the RQT/hRQT complex

Composite ranking (top 12, the panel set). Residue counts are given in **both frames**, because they
differ: `*_human_*` counts residues on the structures (UniProt numbering, before orthologue transfer),
`*_worm_*` counts the residues actually drawn in the panel after transfer to *C. elegans*. Transfer
loses residues with no worm equivalent (eS4 12 -> 9, eL8 5 -> 3). The occluded column is **nested** with the
interface set: an interface residue that also loses probe access is counted in both, as in the figure. The
`*_worm_*` columns match Section 4 and `Ribo_collision_tracks_worm.csv` residue-for-residue.

|   rank | uni   | worm_gene   |   n_models_interface |   max_BSA_A2 |   n_iface_res_human_union |   n_iface_res_worm_union |   n_occl_res_worm_union_nested |   ub_target |   genetic_req |   sensor_dock |   composite |   rank_structural_only |   rank_functional_only |
|-------:|:------|:------------|---------------------:|-------------:|--------------------------:|-------------------------:|-------------------------------:|------------:|--------------:|--------------:|------------:|-----------------------:|-----------------------:|
|      1 | RACK1 | rack-1      |                    3 |        500.7 |                        35 |                       35 |                             72 |         0   |           2   |           2   |         4.5 |                      1 |                      2 |
|      2 | uS10  | rps-20      |                    2 |        402.4 |                        17 |                       17 |                             17 |         2   |           2   |           0   |         4.5 |                      4 |                      1 |
|      3 | eS10  | rps-10      |                    3 |         14.6 |                         2 |                        2 |                             12 |         2   |           1   |           0   |         3.3 |                      6 |                      3 |
|      4 | uS3   | rps-3       |                    2 |        177.7 |                        21 |                       21 |                             34 |         1   |           0.5 |           1   |         2.6 |                      7 |                      4 |
|      5 | eS1   | rpa-2;rps-1 |                    3 |        394.1 |                        16 |                       16 |                             42 |         0.5 |           0   |           0.5 |         2.4 |                      2 |                      6 |
|      6 | uS4   | rps-9       |                    3 |        279   |                        27 |                       27 |                             36 |         0   |           0   |           0   |         1.6 |                      3 |                      8 |
|      7 | eS4   | rps-4       |                    3 |        130.7 |                        12 |                        9 |                             15 |         0   |           0   |           0   |         1.3 |                      5 |                      8 |
|      8 | eS27  | rps-27      |                    1 |         42.4 |                         3 |                        3 |                             12 |         0   |           0   |           1.5 |         1.2 |                     12 |                      5 |
|      9 | eS26  | rps-26      |                    1 |        144.4 |                         7 |                        7 |                             10 |         0   |           0   |           1   |         1.1 |                      9 |                      7 |
|     10 | uS11  | rps-14      |                    2 |         74.5 |                         5 |                        5 |                             14 |         0   |           0   |           0   |         0.8 |                      8 |                      8 |
|     11 | eS7   | rps-7       |                    1 |         81.4 |                         6 |                        6 |                             12 |         0   |           0   |           0   |         0.5 |                     10 |                      8 |
|     12 | eL8   | rpl-7A      |                    1 |         53.1 |                         5 |                        3 |                             23 |         0   |           0   |           0   |         0.4 |                     11 |                      8 |

The two side columns show why the composite is not a structural ranking: **uS10 and eS10 rank 4th and
6th on structure alone but 1st and 3rd on function**, because the ZNF598 acceptor lysines bury little
surface. Conversely **eS1 and uS4 are large contacts with no described collision-specific function**.
RACK1 tops both.

## 2. Track 1 - collision interface (ASA-based, PISA/Levy convention)

For each ribosome copy in each model, solvent-accessible surface area was computed per atom by the
Shrake-Rupley algorithm (194 sphere points, element-specific radii, 1.4 A probe) twice: with the
partner ribosome removed (isolated 80S) and with it present (disome). A residue is an **interface
residue** when it loses surface on complex formation:

```
dSASA = SASA(isolated) - SASA(disome) > 1 A^2
```

This is the definition used by PDBePISA (Krissinel & Henrick 2007, 10.1016/j.jmb.2007.05.022) and is
the basis of the standard interface anatomy of Levy (2010, 10.1016/j.jmb.2010.09.028), under which
each interface residue is further typed from its relative accessibility (rASA, Tien 2013 maximum-ASA
reference):

* **core** - rASA(isolated) >= 25 %, rASA(disome) < 25 % (becomes buried)
* **rim** - rASA(disome) >= 25 % (stays solvent-exposed at the periphery)
* **support** - rASA(isolated) < 25 % (already buried in the monomer)

Non-ribosomal chains (ZAK, EDF1, eRF1, ABCE1, tRNA, mRNA, nascent chain, ions, water) were excluded,
so the interface is ribosome-intrinsic.

**The three models agree on proteins but not on residues.** Per-copy interface sizes are 18 residues
(7QVP), 77 (9RPV) and 88 (rabbit 6HCM+6HCQ), with pairwise residue overlap of Jaccard 0.10-0.12: the
two ribosomes sit at a different rotational register in each deposition. A strict >=2-of-3 consensus
retains only 23 residues over 8 proteins. Track 1 is therefore the **union over the three models** -
the envelope of the interface across the observed registers - with the supporting-model count kept
per residue in `Ribo_collision_tracks_worm.csv` (`n_models`, `models`).

## 3. Track 2 - occluded on collision (protease-sized probe with a connectivity test)

A 1.4 A rolling probe answers "is this residue on the surface", which is not the question a 31 kDa
protease asks. Track 2 uses a **10 A probe calibrated to proteinase K** together with a bulk-solvent
connectivity test, so that an internal cavity is not scored as accessible:

1. voxelise the model at 2.0 A; a voxel is free when a 10 A probe centre fits there
2. label connected components of free space and keep those touching the box boundary (bulk solvent)
3. a residue is **reachable** when any point on its expanded atomic sphere (r + 10 A) lies in bulk-connected free space

A residue is **occluded on collision** when it is reachable in the isolated 80S and not reachable in
the disome, in any of the three models. Track 2 is **nested** with Track 1: an interface residue that also
loses probe access appears on both rows (99 of the 155 worm-mapped interface residues do), so the two
gutter counts are not additive. Interface residues absent from Track 2 are of two kinds - already
unreachable by a 10 A probe in the isolated 80S (no protease-scale access to lose; Levy support residues),
or at the contact rim and still reachable in the disome. Section 3b quantifies both.

**Probe sweep.** Repeating the calculation at 5 A gives 409 fully occluded residues against 719 at
10 A. Of the 252 residues occluded at 5 A but not at 10 A, **100 % are unreachable by a 10 A probe
even in the isolated monosome** - i.e. they carry no state information at protease scale, not a
contradiction between probe sizes. The 10 A set is the assay-relevant one; the 5 A set is the
permissive lower bound. Residue-level agreement between models is markedly better for occlusion
(Jaccard 0.25-0.34) than for contact, as expected for a shadow that is insensitive to small
register shifts.


## 3b. Interface residues and the occluded track

Three classes, in order of frequency. Counts are over the 200 interface residue observations
(model x copy) in `Ribo_interface_vs_occlusion_classes.csv`.

**1. Most interface residues are also occluded (129 of 200, 64 %).**
A contact residue that was reachable by a 10 A probe in the isolated 80S and is not reachable in the
disome satisfies both definitions and appears on both rows (Section 3). These residues have
`probe_class = B` in the table.

**2. It was never readable at protease scale in the first place
(52 of 200, 26 %).**
A 1.4 A water-sized probe reaches into grooves that a 31 kDa protease body cannot enter, so a residue
can lose 1.4 A-probe surface on collision while already being unreachable by a 10 A probe in the
monosome. Occlusion is defined as a *loss* of access, and a residue with no access to lose cannot
show one. These are overwhelmingly Levy **support** residues
(47 of
52) - already buried in the isolated subunit, median rASA in the
disome 0.07, median dSASA only
7.5 A^2. They carry no state information for LiP-MS
and must not be read as "unchanged".

**3. It touches the partner but is not shadowed by it
(19 of 200, 10 %).**
These sit at the periphery of the contact: they bury surface (median dSASA
16.7 A^2) yet a 10 A probe still finds a route to
them in the disome. They have the highest post-collision relative accessibility of the three classes
(median rASA 0.23) and are enriched in Levy
**core** and **rim** rather than support
(16 of
19).

The practical reading: class B is a genuine LiP-MS readout of collision, class C is a contact the assay
cannot see as a protection, and class A is structurally unreadable in either state.


## 3c. Track 3 - sensor docking

Residues of any ribosomal protein within 4.5 A of a collision-sensor atom in the ZAK-bound human disome 9RPV
(Huso 2026), either ribosome copy: ZAKalpha (chains N1/N2) and EDF1 (chain E4). ZNF598 is not modelled in any
deposited disome and is therefore not represented. The track is a different partner from the ribosome-ribosome
contact and is *not* made disjoint from Tracks 1-2 (18 of 115 worm-mapped sensor residues are also interface
residues, 37 also occluded).

Contacts by subunit (human frame): ZAK - RACK1 43, eS27 12, uS3 8, eS17 7; EDF1 - uS3 19, eS26 15, eS30 8,
uS4 6, eS10 4, eS1 1. eS30 has no worm residue map and is dropped on transfer.

Rationale for this track: RACK1's six age-altered peptides largely miss the disome contact (1 of 6) but three of
them lie within 4 A of ZAK (worm 125-131, 150-161, 225-231) and four within 3.5 A of RACK1's own 40S footprint.
RACK1 reads 2/35 interface, 6/48 occluded, 5/43 sensor docking; eS26 reads 15/15 sensor docking - its entire EDF1
footprint sits in protected peptides.

## 4. Transfer to C. elegans and peptide annotation

No C. elegans ribosome structure exists. Rabbit residues were mapped to human by BLOSUM62 pairwise
alignment per subunit (10,558 residue pairs), and human residues to C. elegans through the
per-subunit worm-human residue map. Residue numbering is the entity_poly (UniProt) frame
throughout, which avoids the eight author-numbering offsets recorded in `Ribo_numbering_offsets.csv`.

Track totals after transfer: **155 interface residues over 15 subunits**, **436 occluded residues
(nested) over 31 subunits**, of which 99 are also interface residues. Of these, 29 interface and 43 occluded residues fall inside a >=2-fold, FDR < 0.05
age-altered peptide (day 9 vs day 1).

A further **16 subunits carry occluded residues but no interface residue** - they are shadowed by the
partner ribosome without touching it. The largest are uS5/rps-2 (24 residues), uS2/rps-0 (19),
uS7/rps-5 (15), eS17/rps-17 (13) and uS9/rps-16 (10); the full roster is
`Ribo_collision_occluded_only_subunits.csv`. uS5 is notable because it is a RACK1-dependent
ubiquitination target, so it is collision-relevant without being a contact protein.

Per-subunit hits in the panel set (residues in a >=2-fold changed peptide / residues in the track):

| worm_gene   | subunit   |   n_interface |   in2fold_interface |   n_occluded_nested |   in2fold_occluded_nested |
|:------------|:----------|--------------:|--------------------:|--------------------:|--------------------------:|
| rack-1      | RACK1     |            35 |                   2 |                  72 |                         7 |
| rps-20      | uS10      |            17 |                  12 |                  17 |                        10 |
| rps-10      | eS10      |             2 |                   0 |                  12 |                         1 |
| rps-3       | uS3       |            21 |                   7 |                  34 |                         6 |
| rps-1       | eS1       |            16 |                   0 |                  42 |                         0 |
| rps-9       | uS4       |            27 |                   1 |                  36 |                        14 |
| rps-4       | eS4       |             9 |                   0 |                  15 |                         0 |
| rps-27      | eS27      |             3 |                   0 |                  12 |                         0 |
| rps-26      | eS26      |             7 |                   7 |                  10 |                         8 |
| rps-14      | uS11      |             5 |                   0 |                  14 |                         0 |
| rps-7       | eS7       |             6 |                   0 |                  12 |                         0 |
| rpl-7A      | eL8       |             3 |                   0 |                  23 |                         3 |

## 5. Caveats

* The interface is register-dependent (Section 2); a union track is an envelope, not a per-residue consensus.
* 6HCM/6HCQ is a 6.8 A rigid-body fit - side-chain-level dSASA there is coarse; 7QVP is 3.0 A and 9RPV 2.35 A.
* 9RPV is a ZAK-bound disome; ZAK and EDF1 atoms were excluded, but the register they impose was not.
* A rigid probe on a static model is a lower bound on protease access: it captures neither breathing
  motions nor the ~8-10 residues of extended backbone that the proteinase K cleft requires.
* One rabbit residue (uS7 16, dSASA 1.0 A^2) could not be mapped to human and is excluded.
* Age-altered peptides are **not enriched** at the collision interface (permutation P = 0.88) and sit
  ~13 A further from it than background. These tracks show presence and identity, not enrichment.
