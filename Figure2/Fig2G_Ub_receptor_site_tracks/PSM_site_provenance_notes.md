# Proteasome LiP-MS site analysis — data and methods

Applies the analysis of `helpers/chaperone_lip_conformational_mapping.py` to the 26S
proteasome: reachability of each functional site is established per conformational state
before any age-dependent change is interpreted.

File names below refer to the tables of this analysis. The tables used to draw panel 2G are in
`inputs/`; the other tables are not included in this repository.

## Peptide data

Source: proteome-wide LiP-MS conformation (PK) measurements, WT day 9 versus day 1
(`Proteome_peptides_background.csv`, 50,709 peptides). Proteasome set = 877 peptides over
36 genes (`PSM_peptides_aging.csv`): PAS-1–7 (20S α), PBS-1–7 (20S β), RPT-1–6, RPN-1–13,
plus extrinsic RAD-23, DDI-1, UBH-4. Sign convention: negative log₂ = less
protease-accessible (protected). Proteome median log₂ = −0.0366, retained as the global
offset control; offset-corrected values are carried in the peptide table but no
conclusion depends on the correction. Protein-level abundance and solubility
(`PSM_abundance_solubility.csv`) from Table S1B of the manuscript, same contrast.

## Structures

| PDB | State | Role | Chains used |
|---|---|---|---|
| 5GJR | resting human 26S (double-capped) | resting reference; one RP retained plus both CP rings | 46 |
| 6MSB | substrate-engaged E_A1, 2 ubiquitins bound | ubiquitin-contact site definition | 46 |
| 6MSJ | translocating E_D1, substrate chain modelled | substrate-contact site definition | 46 |
| 6MSK | translocating E_D2, substrate chain modelled | engaged reference | 46 |
| 5V1Y | RPN-13 Pru–RPN-2(940–953)–ubiquitin ternary complex, 1.42 Å | Pru interface definition | 6 |

Non-proteasomal chains (ubiquitin, substrate) were excluded from every reachability and
displacement calculation, so comparisons are intrinsic to the particle. For 5GJR the RP
retained was selected geometrically (chains on one side of the CP principal axis), giving
the same 46-chain composition as the single-capped engaged states.

## Numbering audit (`PSM_numbering_audit.csv`)

All chains verified against UniProt with ≥99% residue-identity match. Non-zero author →
UniProt offsets found and applied: β1 +34, β2 +43, β5 +59, β6 +28, β7 +45 (propeptide
numbering), α2 +1, α7 +1, and RPN-12 +93 in the 6MSB/6MSJ/6MSK series — the last one
outside the helper's default ±30 search window and only found by widening it to ±120.
Modelled coverage per subunit is in `PSM_modelled_coverage.csv`; RPN-10 is 51% modelled
(UIMs absent) and RPN-13/ADRM1 is absent from all 26S depositions.

## Reachability

`reachability_by_residue()` — voxelisation at 1.6 Å, flood fill from the grid boundary,
residue reachable if any atom touches the bulk-connected region. This is not SASA: a
rolling probe enters the CP chamber, a flood fill does not. Probe radii 3, 5, 7, 10 Å;
10 Å is the default calibrated to proteinase K (31 kDa, 279 aa, Rg 16.6 Å, catalytic
Ser224 9.4 Å below the surface). Whole-particle reachability at 10 Å: 19.8% (CP) and
26.5% (RP) in the resting state — comparable to the ~25% reported for open TRiC.
Outputs: `PSM_reachability_long.csv.gz` (per residue per state per probe, human
numbering), `PSM_probe_sweep_by_site_class.csv`.

Assay-side validation: cleavage termini (±1 residue) of detected peptides are more
reachable than length-matched random windows drawn from the same proteins, at every
probe radius (10 Å: 0.282 vs 0.235, P = 6.2 × 10⁻⁴; 5 Å: 0.456 vs 0.399,
P = 4.6 × 10⁻⁵; one-sided Mann-Whitney).

## Functional sites (`PSM_human_functional_sites.csv`)

Defined from the structures:

- **RPN-1 T1 ubiquitin-docking site** — residues within 4.5 Å of the bound ubiquitins in
  6MSB: E306, D310, V311, E315, N457, E458, C459, P461, A462, L463.
- **RPT-5 N-domain ubiquitin contact** — same calculation: K56, S57, V59, L60, K74.
- **Translocation channel / substrate contacts** — residues within 4.5 Å of the modelled
  substrate in 6MSJ and 6MSK; recovers the canonical pore-1 motifs (RPT-2 K258-Y259-L260,
  RPT-3 K238-Y239-L240, RPT-4 K206-Y207-I208, RPT-6 K222-F223-I224), the pore-2 loops and
  the RPN-11 Ins-1 region.
- **RPT nucleotide pockets** — residues within 4.5 Å of ATP/ADP/Mg²⁺ (116 residues over
  six RPT subunits).
- **RPN-11 catalytic Zn site** — residues within 3.0 Å of the Zn²⁺ ion.
- **20S β catalytic sites** — Thr1 in mature numbering verified as THR at UniProt 35
  (β1/PSMB6), 44 (β2/PSMB7) and 60 (β5/PSMB5), plus all residues within 8 Å of the Thr1
  Oγ1 in the same subunit.
- **20S α-ring gate** — N-terminal residues 1–12 of α1–α7 (definition, not computed).
- **RPN-13 Pru interfaces** — ubiquitin-contacting and RPN-2-contacting residues computed
  separately from 5V1Y.
- **RPN-10 UIM** — UniProt annotation (P55036 UIM 1 211–230, UIM 2 282–301); unmodelled
  in the structures, so readability undetermined.

## Orthologue mapping and site transfer

Worm ↔ human subunit assignment by BLOSUM62 pairwise alignment with a length-ratio filter
of 1.6 (`PSM_orthologue_map.csv`); every assignment is 1:1 and beats its runner-up by
≥1.5-fold in identity (RPT subunits 79–86%, α 50–67%, β 34–52%, RPN 35–75%). Sites
transferred with `transfer_sites()`; per-class residue identity
(`PSM_sites_transferred_worm.csv`): translocation channel 100%, RPN-11 Zn 100%,
nucleotide pockets 91%, β catalytic pockets 89%, α gate 88%, RPN-13 Pru–Ub 63%, RPN-10
UIM 60%, RPT-5 Ub contact 60%, RPN-13 Pru–RPN-2 45%, **RPN-1 T1 30%**. The last value is
well below the 80–90% expected for a genuinely conserved site, so the T1 assignment in
*C. elegans* is regional, not residue-level.

Isoform check: the RPN-13 accession used for the peptide coordinates (A0A2K5ATW5, 406 aa)
and the SwissProt canonical (Q09289, 374 aa) are identical over residues 1–349 and both
annotate Pru at 13–131, so cited Pru coordinates are frame-safe. RAD-23 domains
transferred from human RAD23B (P54727): UBL 1–79, UBA1 128–167, STI1 194–237,
UBA2 277–318.

## Conformational change

Resting (5GJR) → engaged E_D2 (6MSK), superposed on the proximal β-ring only
(1,443 Cα, anchor RMSD 1.4 Å). Ring-consistent copy pairing was required: pairing CP
copies by residue overlap instead of by ring proximity produced anchor RMSDs of 49–84 Å
and nonsensical displacements. Per-residue values in
`PSM_displacement_resting_vs_ED2.csv`: `disp_global_A` (rigid-body plus internal, CP
frame) and `disp_intrinsic_A` (self-superposed, internal only). Medians: CP 1.64/0.64 Å,
RP 17.40/3.79 Å; largest RP repositioning RPN-1 42.3 Å, RPN-10 39.7 Å, RPN-9 34.9 Å;
largest intrinsic change RPN-1 13.1 Å.

New interfaces on engagement (`PSM_engagement_new_interface_residues.csv`): the two-part
criterion (>6 Å from every other chain when resting AND >20 Å² additional surface buried
when engaged, symmetry copies reduced by minimum distance) selects 240 residues, median
resting distance 8.0 Å and median 41 Å² newly buried — i.e. the criterion is not
selecting pre-existing contacts.

## Statistics (`PSM_statistics_summary.csv`, `PSM_permutation_tests.csv`)

Positional permutation preserves peptide length and protein composition (20,000 draws).
All mechanistic enrichment tests are null: curated sites P = 0.51, engagement-occluded
residues P = 0.22, engagement displacement P = 0.88, new interfaces P = 0.30; per-class
Fisher tests all OR ≤ 1.63, minimum P = 0.48. The surviving positive result is the
RP-versus-CP difference in the *frequency* of two-fold changes (Fisher OR 3.15,
P = 0.034).

## Limitations

- No *C. elegans* proteasome structure; readability is a human-proxy calculation.
- A rigid probe on static models cannot capture breathing motions or the ~8–10 residues of
  extended backbone the proteinase K cleft requires — reachability is a lower bound.
- RPN-13/ADRM1 absent and RPN-10 UIMs unmodelled in the 26S depositions.
- Native lysate contains free 20S and partly disassembled particles; the holoenzyme
  calculation applies to the assembled fraction.
- Site-class denominators are not comparable (10 residues for RPN-1 T1 versus 116 for the
  nucleotide pockets).
