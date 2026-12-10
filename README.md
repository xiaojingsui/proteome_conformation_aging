# Systemic Conformational Remodeling Precedes Proteostasis Collapse in Aging and Stress

Analysis and figure code for the manuscript by Sui *et al.* (Morimoto laboratory, Northwestern University).

## Abstract

Aging and proteotoxic stress compromise proteome stability, leading to enhanced metastability, aggregation, and eventual proteostasis collapse. However, the magnitude and classification of proteome-wide structural changes and their downstream functional consequences at the organismal level are not well understood. Here, we employed quantitative structural proteomics coupling limited proteolysis with tandem mass tag-based mass spectrometry (TMT-LiP-MS) to map the dynamic conformational landscape of the *Caenorhabditis elegans* proteome during aging and forms of proteotoxic stress. In early aging, one-third of the proteome undergoes significant and persistent structural alterations. These age-associated shifts primarily target key components of the proteostasis network, including chaperones, proteasomes, and ribosomes, altering sites that directly impact functional states. Conformationally altered proteins show increased interaction with proteasomes, associated with proteasomal decline in aging. In young animals, single metastable proteins including expression of expanded polyglutamine (polyQ) and a missense mutation in myosin in muscle have adaptive and maladaptive effects on the proteome in a cell-non-autonomous, proteotoxicity-dependent manner, but all converge with aging on a core of the proteostasis network. Together, our findings suggest a positive feedback loop of the accumulation of metastable proteins and proteostasis decline to proteome remodeling in aging and stress.

## About this repository

This repository contains the custom Python code used for the proteomics data analysis, structural mapping and figure generation of the computational panels of main Figures 1–7.
The data are measurements of protein conformation (TMT-LiP-MS, proteinase K accessibility), solubility (soluble vs. IGEPAL-insoluble pellet) and total abundance across the *C. elegans* proteome during early aging (day 1/6/9), in polyQ-expansion strains (Q24/Q35/Q40), in myosin-ts (*unc-54(e1301)*) animals at 15 °C and 25 °C, and in Q35 animals during aging, together with the proteins that co-purify with proteasomes during aging.

## Repository layout

```
Figure1/ … Figure7/      one folder per main figure
  README.md              panel → source table, inputs and notes
  panel_source_map.csv   the same table in machine-readable form
  Fig<N><letter>_…/      code for that panel (Jupyter notebook, Python script and/or ChimeraX .cxc)
  helpers/, shared/      modules used by several panels
panel_source_map.csv     all 49 panels in one table
```

Notebook outputs are cleared. Cell numbers quoted in the per-figure READMEs refer to the notebooks in this repository.

## Panel index

| Panel | Description | Primary source file (inside the figure folder) |
|---|---|---|
| 1A | Experimental workflow schematic (conformation / solubility / total abundance) | — (no code: Illustrator schematic) |
| 1B | Volcano plots: PK accessibility (peptides), solubility, total abundance; d6 and d9 vs d1; PN hits in red | `Fig1B_volcano/Fig1B_volcano_plots_PN.ipynb` |
| 1C | Bar plot: number of proteins significantly changed (d6 light teal, d9 dark teal) and detected (grey), broken y-axis | `Fig1CDE_counts_venn_percent/Fig1CDE_protein_counts_venn_percent.ipynb` |
| 1D | Venn diagrams of proteins altered at d6 vs d9 (conformation, solubility, total) | `Fig1CDE_counts_venn_percent/Fig1CDE_protein_counts_venn_percent.ipynb` |
| 1E | Percentage of detected proteome altered (d6 light teal, d9 dark teal) | `Fig1CDE_counts_venn_percent/Fig1CDE_protein_counts_venn_percent.ipynb` |
| 1F | GO enrichment bars (-log10 FDR) at d9 for conformation / solubility / total, with PN category and PN removed from protein metabolic process | `Fig1F_GO_bars/Fig1F_GO_bars_PN.ipynb` |
| 1G | Tissue bullseye: inner ring tissues (muscle/hypodermis/intestine/neurons), outer rings fraction altered at d6 and d9; conformation / solubility / total | `Fig1G_tissue_bullseye/Fig1G_tissue_bullseye_conformation.ipynb` |
| 2A | Integrative heatmap (conformation / solubility / total abundance, d6 & d9 vs d1) of age-altered-conformation proteins in 9 clusters C1-C9 (155/150/71/229/503/159/110/199/170) + per-cluster GO dot plot | `Fig2A_integrative_heatmap_clusterGO/20251211_polyQ_aging_Python_pel_wt_d9_impute_Limma_D169-PK_solubilityCombined_WCL_heatmap_manual_clustering-Change_color.ipynb` |
| 2B | Protected (purple) DAF-21/HSP90 peptides mapped onto human HSP90 client-maturation complex PDB 7KRJ | `Fig2B_HSP90_7KRJ_structure/20260626_polyQ_aging_Python_pel_wt_d9_impute_Limma_D169-PK_HSP90_structure.ipynb` |
| 2C | DAF-21 site track: log2(d9/d1) of altered peptides over ATP-pocket, client (GR) interface and HOP/STI-1 interface residues (4/28, 4/23, 2/9); NTD/MD/CTD bar | `Fig2C_HSP90_site_track/render_hsp90_3trk_2in.py` |
| 2D | Altered TRiC subunit peptides (purple decreased / blue increased PK accessibility) on human TRiC-tubulin PDB 7TTT | `Fig2D_TRiC_7TTT_structure/20260626_polyQ_aging_Python_pel_wt_d9_impute_Limma_D169-PK_TRiC_structure.ipynb` |
| 2E | % of known HSP90 clients and TRiC substrates among proteins with unaltered vs age-altered conformation (HSP90 7.16 vs 8.63 %; TRiC 2.20 vs 4.99 %) | `Fig2E_chaperone_client_percentage/20260113_polyQ_aging_Python_Limma_PK_POI_HSP90_CCT_client_enrichment_summary.ipynb` |
| 2F | Left: altered 26S proteasome peptides on substrate-engaged human 26S PDB 6MSE (RP lid/base/AAA+, CP alpha/beta rings). Right: same particle coloured by C-alpha displacement substrate-free (5GJR; Rpn1 1-105 & Rpn3 gaps from 9NKF) -> substrate-engaged E_D2 (6MSK), 0-45 A, with changed subunits labelled | `Fig2F_proteasome_6MSE_structure/20260626_polyQ_aging_Python_pel_wt_d9_impute_Limma_D169-PK_proteasome_structure.ipynb` |
| 2G | Site tracks of ubiquitin receptors RPN-1 (T1 site 7/36; residues displaced >=10 A 37/803) and RPN-13 (Pru loops 3/23) and shuttle factor RAD-23 (UBL/STI1/UBA) | `Fig2G_Ub_receptor_site_tracks/render_receptors_2in.py` |
| 2H | % of ubiquitinated proteins (Vilchez Ub proteome) among unaltered vs age-altered-conformation proteins (17.34 vs 30.11 %; chi-square p = 1.3e-19) | `Fig2H_ubiquitination_percentage/20251203_polyQ_aging_Python_Limma_ProteinOfInterest-Compare_with_literature_PK_POI_Ub_phosphorylation_commonly_identified_Ub.ipynb` |
| 2I | Altered ribosomal-protein peptides on human collided disome PDB 7QVP (40S light blue, 60S white, colliding interface pink; leading/colliding ribosomes; interface proteins labelled) | `Fig2I_collided_ribosome_7QVP_structure/20260626_polyQ_aging_Python_pel_wt_d9_impute_Limma_D169-PK_ribosome_structure.ipynb` |
| 2J | Site tracks of RACK1 (RACK-1; 7/72 collision-occluded residues) and uS10 (10/17): log2(d9/d1) strips + collision-occluded residue ticks (probe-reachable on isolated 80S but not on the disome) | `Fig2J_collision_site_tracks/build_collision_gridfmt.py` |
| 2K | % of proteins whose nascent chains show age-dependent ribosome pausing among unaltered vs age-altered-conformation proteins (12.24 vs 21.42 %; chi-square p = 2.8e-150) | `Fig2K_ribosome_pausing_percentage/20251203_WT_aging_Ribosome_age_dependent_pausing_enrichment.ipynb` |
| 3A | Schematic of rpn-11::htbh allele and proteasome purification workflow | — (no code: Illustrator schematic) |
| 3B | Native-PAGE (Me4BodipyFL-Ahx3Leu3VS) of input/purified proteasomes; negative-stain EM of 26S/30S | — (no code: gel image + EM micrographs) |
| 3C | Native-PAGE of proteasomes purified at day 1/6/9, Coomassie and activity probe | — (no code: gel images) |
| 3D | 30S proteasome activity (probe/Coomassie, relative to day 1), mean ± s.e.m., t-test | `Fig3D_30S_activity_Fig1style.py` |
| 3E | Volcano, proteasome co-purifying proteins day 9 vs day 1 (≥1.5-fold, FDR ≤ 0.05; 19S/20S/regulators/Ub coloured; rad-23, ddi-1, ubh-4, psme-3, png-1, vit-1..6 labelled) | `Fig3E_3G_20260115_aging_purified_proteasome_volcano_venn.ipynb` |
| 3F | GO BP (left) / CC (right) enrichment bars for proteins with increased proteasome association in aging (Table S2 'Fig 3F' rows) | `Fig3F_GO_bars_Fig1style_driver.py` |
| 3G | Venn: age-enhanced proteasome association (650) vs age-altered conformation (1756); 335 / 315 / 1441; hypergeometric test | `Fig3E_3G_20260115_aging_purified_proteasome_volcano_venn.ipynb` |
| 4A | Experimental design schematic (WT, Q24, Q35, Q40 at day 1). | — (no code: Illustrator schematic) |
| 4B | Bar chart: number of proteins with significant conformation / solubility / total-abundance change (>=2-fold, FDR<=0.05) in Q24, Q35, Q40 vs WT, plus quantified proteins (grey); broken y-axis. | `Fig4B_counts_bar/Fig4B_20260626_polyQ_number_proteins_peptides_comparison.ipynb` |
| 4C | Venn diagrams (venn3) of proteins with altered conformation / solubility / total abundance in Q24, Q35, Q40. | `Fig4C_4E_venn_overlap_aging/Fig4C_4E_20260703_polyQ_venn_diagram_overlap_aging.ipynb` |
| 4D | Tissue bullseye: tissue-specific PK-quantified proteins (muscle/hypodermis/intestine/neuron; Kaletsky 2018 lists) and fraction with >=1 peptide altered in PK accessibility (>=2-fold, FDR<=0.05) in Q24/Q35/Q40 vs WT day 1. | `Fig4D_tissue_bullseye/Fig4D_fig4_v18_add_tissue_panel.py` |
| 4E | Percentage of proteins altered (conformation / solubility / total) in Q24, Q35, Q40 that are also altered in WT day 9 vs day 1. | `Fig4C_4E_venn_overlap_aging/Fig4C_4E_20260703_polyQ_venn_diagram_overlap_aging.ipynb` |
| 4F | GO bars (-log10 FDR, n per category) for Q40 conformation / solubility / total; PN category = curated PN list; PN proteins removed from "protein metabolic process". | `Fig4F_GO_bars_PNpatched/Fig4F_20260720_Q40_GO_PMP_PNremoved.ipynb` |
| 4G | Top: integrative heatmap (conformation, solubility, total; Q24/Q35/Q40 vs WT) for proteins with altered conformation in >=1 polyQ line, sorted into 9 trajectory clusters (sol/abundance >=1.5-fold, FDR<=0.05). Bottom: per-cluster GO dot plot (Fisher/BH, FDR<0.05). | `Fig4G_integrative_heatmap_clusterGO/Fig4G_top_20260503_polyQ_integrative_heatmap_manual_clustering_export_GO.ipynb` |
| 5A | Sarcomere organization schematic | — (no code: schematic) |
| 5B | Volcano plots: peptide PK accessibility (top) and total protein abundance (bottom), myosin-ts vs WT at 15 C and 25 C | `Fig5B_volcano/Fig5B_PK_oriented_volcano.py` |
| 5C | PK accessibility (log2 myosin-ts/WT) of significantly altered myosin (UNC-54) peptides in 4 biological replicates, 15 C and 25 C | `Fig5C_myosin_peptides/Fig5C_PK_direction.py` |
| 5D | UNC-54 motor domain (AlphaFold2 AF-P02566-F1) cartoon + 5 A-probe surface; PK sites Q220, Y189, A578 coloured by direction; G387R in green | `Fig5D_UNC54_structure/20250604_myosin_ts_ResidueDepth_ChimeraX_UNC54_surface_color.ipynb` |
| 5E | Residue depth of PK sites with altered accessibility (15 C, 25 C) vs all residues of the MS-identified proteome (AlphaFold2); box plot, Mann-Whitney U | `Fig5E_residue_depth/20250710_summary_myosin-ts_comparison-PK_AlphaFold_ResidueDepth-Copy1.ipynb` |
| 5F | GO terms enriched among proteins with altered conformation at 15 C (light purple) and 25 C (dark purple); dot size = observed count | `Fig5F_GO_dotplot/20250811_GO_analysis_myosin_ts_PK_25C_15C_compare_PK_WCL_solubility.ipynb` |
| 5G | Heatmaps of conformation (count + median \|log2FC\| of altered peptides), solubility and total abundance for sarcomeric proteins and chaperones, 15 C (top) and 25 C (bottom) | `Fig5G_heatmaps/20250725_myosin_ts_15C_sarcomere_chaperone_heatmap_Solubility.ipynb` |
| 5H | HSP-16.48 PK accessibility changes (15 C top, 25 C bottom) mapped by alignment onto the SIP-1 dimer (PDB 4YDZ) with docked C-terminal segments; site outlines (NTR, beta6+7 interface, beta4/beta8 pocket, I-X-I motif) | `Fig5H_HSP16-48_on_SIP1_structure/step1_build_SIP1_4YDZ_dimerAB_docked_Cterm.py` |
| 5I | PK accessibility along the HSP-16.48 sequence at 15 C and 25 C with functional-site tracks and NTR/ACD/CTR domain bar | `Fig5I_HSP16-48_site_tracks/Fig5I_HSP16-48_myosinTS_2strip_site_tracks.py` |
| 5J | Confocal images of endogenous HSP-16.48::mCherry and HSP-16.2::mCherry, WT vs myosin-ts, 15 C and 25 C | — (no code: microscopy images) |
| 6A | Heatmap of 529 PN proteins with altered conformation (>=2-fold, FDR<=0.05) in >=1 of 7 conditions (WT d6/d9, Q24/Q35/Q40, myosin-ts 15/25 C); median /log2FC/ of altered peptides; 7 stress-family clusters (46/127/33/6/75/20/222); PN-branch strip | `Fig6A_6B_PN_heatmap_GO/build_fig6_panels_AC_vsProteome.py` |
| 6B | GO terms over-represented among PN members of each cluster vs the 4,179 quantified proteins (PANTHER Fisher exact, BH FDR<=0.05); dot size = n, colour = -log10 FDR, square = PN branch | `Fig6A_6B_PN_heatmap_GO/fetch_fig6B_go_panther.py` |
| 6C | Design of the WT vs Q35 aging comparison (d1/d6/d9, single 18-plex TMTpro; conformation, solubility, total abundance) | — (no code: schematic) |
| 6D | GO terms enriched among proteins with Q35-specific age-dependent conformational changes: >=2-fold genotype x age interaction log2[(Q35 d9/d1)/(WT d9/d1)], FDR<=0.05 (753 peptides / 477 proteins); bars = log2 fold enrichment | `Fig6D_Q35_specific_aging_GO/20260704_GO_analysis_Q35_specific_aging_ProteinConformation_barplot.ipynb` |
| 6E | PK accessibility changes of Q35 d9 vs WT d1 on HSP90 (7KRJ), TRiC (7TTT), 26S proteasome (6MSE), collided disome (7QVP); cyan/purple = also altered in WT d9, orange/red = Q35-only (>=2-fold, FDR<=0.05) | `Fig6E_Q35d9_structures/cxc_paletteA_FINAL_v18/{HSP90_map_7KRJ,TRiC_map_7TTT,proteasome_map_6MSE,ribosome_map_7QVP}_q35d9_novelty_paletteA.cxc` |
| 7A | Hallmarks-of-aging wheel: day 9 conformationally altered proteins assigned to the 12 hallmarks (López-Otín 2023); circle area ∝ n; red = enriched versus the quantified proteome (loss of proteostasis = curated PN list, 443 proteins), grey = not enriched, open circles = n < 3 | `Fig7AB_hallmarks_from_values.py` |
| 7B | Fold enrichment of each hallmark among age-altered proteins versus the quantified proteome (dashed line = 1); dot size = n altered; red = enriched (one-sided Fisher's exact test, FDR < 0.05), grey = not enriched | `Fig7AB_hallmarks_from_values.py` |

Panels marked *no code* are schematics drawn in Adobe Illustrator or primary images (native-PAGE, electron micrographs, confocal microscopy). Final figure assembly (panel letters, lettering, structure call-outs) was done in Illustrator and is not reproduced here.

## Data inputs

The scripts read the processed quantification tables (limma output for each comparison and fraction, the curated proteostasis-network list, and the tissue-specificity, chaperone-client and structural annotations). These tables are provided as Supplementary Tables S1–S3 of the manuscript, and the raw mass-spectrometry data have been deposited in the ProteomeXchange Consortium database via the PRIDE partner repository (the dataset identifier is given in the manuscript).

Paths inside the notebooks and scripts point to the authors' local data folder (`…/Collaborate with Miguel/…`), written as `DATA_DIR/` in the per-figure READMEs; set the `data_folder` and path variables at the top of each notebook to the location of the downloaded tables. In a few scripts the placeholders `<INPUT_DIR>/…` and `<WORK_DIR>/…` mark input files produced by a preceding step or downloaded from public databases, and a scratch folder; the README of the corresponding figure folder lists them.

Gene Ontology enrichment was run with PANTHER (web server or REST API; Fisher's exact test, Benjamini–Hochberg FDR); the exported result tables are the inputs of the plotting notebooks. Limma differential analysis was run in R; those scripts are not part of this repository.

## Software

Python ≥ 3.11 (3.12 or later for `Figure5/Fig5I_*`) with `numpy`, `pandas`, `scipy`, `scikit-learn`, `statsmodels`, `matplotlib`, `seaborn`, `matplotlib-venn`, `upsetplot`, `biopython`, `gemmi`, `pymol-open-source`, `openpyxl`, `requests`, `nbformat`/`nbconvert` (headless notebook runners) and `pymupdf` (page composition only); see `requirements.txt`. Structure images were rendered with UCSF ChimeraX 1.8+ by opening the `.cxc` command files (`chimerax --script file.cxc`). Residue depth was calculated with Biopython's `ResidueDepth` (MSMS). All figures use Arial 7 pt text.

## Reproducibility notes

- Most panels are drawn by a notebook or script that runs from the processed tables. A few site-track and structure scripts (Fig 2G, 2J and 6E) are excerpts from interactive sessions and expect objects in memory; the per-figure READMEs name these objects, and the tables they held are provided as CSV files.
- Structure panels are regenerated by opening the `.cxc` files in ChimeraX; labels and colour keys were added in Illustrator.
- Folder and notebook names carry the dates of the working files from which they were taken.

## Citation

Sui X. *et al.* Systemic Conformational Remodeling Precedes Proteostasis Collapse in Aging and Stress (manuscript in preparation, 2026).

## License

MIT (see `LICENSE`).
