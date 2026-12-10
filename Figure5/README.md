# Figure 5 — Myosin-ts misfolding triggers extensive proteome instability and a chaperone-selective response at the permissive temperature

Code and small input tables for the computational panels of main Figure 5.

Dataset: TMT-LiP-MS of *C. elegans* myosin-ts (*unc-54(e1301)*, G387R) versus WT at 15 °C and 25 °C, day 1 adults; conformation (PK accessibility), solubility and total abundance (WCL); limma statistics (FDR ≤ 0.05, ≥ 2-fold).

Sign convention: for fully tryptic peptides a negative log2FC means increased PK accessibility; for semi-tryptic peptides a positive log2FC means increased PK accessibility (see the docstring of `Fig5B_volcano/Fig5B_PK_oriented_volcano.py`).

Notebook outputs are cleared. Input paths in the notebooks refer to the authors' data folder (`DATA_DIR` below; the TMT, limma and residue-depth tables are under `DATA_DIR/feb_4_22/`). In the 5H and 5I scripts, `<INPUT_DIR>` marks the folder that holds the input files of each step (structure files downloaded from the RCSB PDB and outputs of the preceding steps); the small input tables are provided under `inputs/`.

## Panel → source

| Panel | Description | Source file(s) | Key inputs |
|---|---|---|---|
| 5A | Sarcomere organization schematic | — (no code: schematic) | — |
| 5B | Volcano plots: peptide PK accessibility (top) and total protein abundance (bottom), myosin-ts vs WT at 15 C and 25 C | Fig5B_volcano/Fig5B_PK_oriented_volcano.py (+ source_notebooks/20250627_*15C* and *25C* .ipynb, cells 0-25 re-executed by the script) | limma outputs DATA_DIR/feb_4_22/limma/from_limma/myosin_ts_{corrected_pk,corrected_to,to,wcl}_limma.csv; TMT protein/peptide tables in DATA_DIR/feb_4_22; Fig5B_abundance_plotdata.csv (bundled); Fig5B_PK_oriented_plotdata.csv.gz (not included; rebuilt with `--rebuild`) |
| 5C | PK accessibility (log2 myosin-ts/WT) of significantly altered myosin (UNC-54) peptides in 4 biological replicates, 15 C and 25 C | Fig5C_myosin_peptides/Fig5C_PK_direction.py (+ Fig5C_myosin_replicates.csv; imports run_pipeline from Fig5B_PK_oriented_volcano.py for --rebuild) | Fig5C_myosin_replicates.csv (bundled; per-replicate corrected_log2_fc_comparedby_wt_T_pk_ts_T_rN from DATA_DIR/feb_4_22/limma); Fig5B pipeline |
| 5D | UNC-54 motor domain (AlphaFold2 AF-P02566-F1) cartoon + 5 A-probe surface; PK sites Q220, Y189, A578 coloured by direction; G387R in green | Fig5D_UNC54_structure/20250604_myosin_ts_ResidueDepth_ChimeraX_UNC54_surface_color.ipynb (code cell 48 = generate_chimerax_script, writes chimerax_script_P02566_*.cxc and runs ChimeraX 1.8); Fig5D_key_red_only.svg (colour key) | AlphaFold model AF-P02566-F1-model_v4.pdb; residue-depth tables (file_path_rd, file_path_rd_myosin) in DATA_DIR/feb_4_22/analyzed; limma outputs; DATA_DIR/feb_4_22/resource/myosin_ts_annotation_chaperone_sarcomere.xlsx |
| 5E | Residue depth of PK sites with altered accessibility (15 C, 25 C) vs all residues of the MS-identified proteome (AlphaFold2); box plot, Mann-Whitney U | Fig5E_residue_depth/20250710_summary_myosin-ts_comparison-PK_AlphaFold_ResidueDepth-Copy1.ipynb | DATA_DIR/feb_4_22/analyzed/alphafold_residue_depth_ref_identified_proteome{myo_ts_15,myo_ts_25}export_for_summary.csv |
| 5F | GO terms enriched among proteins with altered conformation at 15 C (light purple) and 25 C (dark purple); dot size = observed count | Fig5F_GO_dotplot/20250811_GO_analysis_myosin_ts_PK_25C_15C_compare_PK_WCL_solubility.ipynb | PANTHER over-representation exports (Fisher, FDR; organism 6239) DATA_DIR/feb_4_22/analyzed/GO/myosin_ts_pk_poi_{15c,25c}_go_{bp,cc,mf}.txt |
| 5G | Heatmaps of conformation (count + median \|log2FC\| of altered peptides), solubility and total abundance for sarcomeric proteins and chaperones, 15 C (top) and 25 C (bottom) | Fig5G_heatmaps/20250725_myosin_ts_15C_sarcomere_chaperone_heatmap_Solubility.ipynb ; Fig5G_heatmaps/20250725_myosin_ts_25C_sarcomere_chaperone_heatmap-Solubility_add_hsp1.ipynb ; Fig5G_heatmaps/myosin_ts_annotation_chaperone_sarcomere_20250428.xlsx | DATA_DIR/feb_4_22/limma/from_limma/myosin_ts_{corrected_pk,corrected_to,to,wcl}_limma.csv; DATA_DIR/feb_4_22/resource/myosin_ts_annotation_chaperone_sarcomere_20250428.xlsx (bundled) |
| 5H | HSP-16.48 PK accessibility changes (15 C top, 25 C bottom) mapped by alignment onto the SIP-1 dimer (PDB 4YDZ) with docked C-terminal segments; site outlines (NTR, beta6+7 interface, beta4/beta8 pocket, I-X-I motif) | Fig5H_HSP16-48_on_SIP1_structure/step1_build_SIP1_4YDZ_dimerAB_docked_Cterm.py; step2_transfer_HSP16-48_peptides_to_SIP1_numbering.py; step3_build_structmap_sip1.py; step4_render_sip1_v2_pymol.py; step5_render_sip1_v3_masks_pymol.py; step6_composite_Fig5H_siteOutlines_front.py; inputs/ (PDB, csv, json) | PDB 4YDZ (RCSB, ASU + assembly 1); HSP-16.48 peptide values from Fig_HSP16-48_myosinTS_HSP90format.svg / shsp_peptides_myosin_ts.csv (Fig 5I inputs); HSP16_functional_sites_consensus.csv; PyMOL (open-source) renders |
| 5I | PK accessibility along the HSP-16.48 sequence at 15 C and 25 C with functional-site tracks and NTR/ACD/CTR domain bar | Fig5I_HSP16-48_site_tracks/Fig5I_HSP16-48_myosinTS_2strip_site_tracks.py ; inputs_build/build_shsp_peptides_myosin_ts.py ; inputs_build/build_HSP16_functional_sites_consensus.py ; inputs_build/build_HSP16_functional_sites_from_SIP1_4YDZ.py ; inputs/*.csv ; shared/20250519_myosin_ts_limma_PK_POI_real_longevity.ipynb ; shared/sui_pk_preamble.py | shsp_peptides_myosin_ts.csv (from cells 0-25 of shared/20250519_myosin_ts_limma_PK_POI_real_longevity.ipynb, DATA_DIR/feb_4_22 limma tables); HSP16_functional_sites_consensus.csv (26 sHSP PDB structures incl. 4YDZ, 4M5S, 3L1G, 6GJH, 1GME, 8WP9...); HSP16_functional_sites_from_SIP1_4YDZ.csv; UniProt REST for sequences |
| 5J | Confocal images of endogenous HSP-16.48::mCherry and HSP-16.2::mCherry, WT vs myosin-ts, 15 C and 25 C | — (no code: microscopy images) | — |

Machine-readable version: `panel_source_map.csv`.

## Notes

- **5A** and **5J** are a schematic and confocal images (no code).
- **5B.** The script draws the PK-accessibility volcano plots (top) and the total-abundance volcano plots (bottom, from `Fig5B_abundance_plotdata.csv`). The peptide-level plot data (`Fig5B_PK_oriented_plotdata.csv.gz`) are not included and are rebuilt with `--rebuild`, which re-executes cells 0–25 of the source notebooks on the limma tables; the significant peptides are listed in `Fig5B_significant_peptides_PK_direction.csv`.
- **5C.** Drawn from `Fig5C_myosin_replicates.csv`; `--rebuild` regenerates the table through the 5B pipeline.
- **5D.** Code cell 48 of the notebook (`generate_chimerax_script`) writes the ChimeraX scripts `chimerax_script_P02566_*.cxc` (probe radius 5 Å, white surface, bwr colouring of the PK sites) and runs ChimeraX; the scripts are regenerated by running the notebook. `alternate_palette/` contains a variant of that cell with a different colour scheme and its two `.cxc` outputs, which are not used in the figure. Labels and the colour key were assembled in Illustrator.
- **5E.** Cell 11 of the notebook draws the box plot (whiskers at the 10th and 90th percentiles; order proteome, 15 °C, 25 °C). The statistical test quoted in the legend is not part of this notebook.
- **5F.** Cell 14 draws the dot plot (`myosin_ts_dotplot_ranked.svg`); the GO terms shown are selected in the notebook (`select_go`).
- **5G.** The notebooks write `PK_sig_to_sol_myosin_ts_{15,25}_{sarcomere,chaperone}.svg`.
- **5H.** Six steps: build the SIP-1 dimer with docked C-terminal segments from PDB 4YDZ (step 1), transfer the HSP-16.48 peptides to SIP-1 numbering by alignment (step 2), build the per-residue colour map (step 3), render with open-source PyMOL (steps 4 and 5) and composite the renders with the site outlines (step 6, output `Fig_HSP16-48_on_SIP1_4YDZ_PKmap_siteOutlines_front_myosinTS.svg`).
- **5I.** The script reads the three tables in `inputs/` and writes `Fig_HSP16-48_myosinTS_2strip_noConflict.svg` and the counts table `counts_HSP16-48_myosinTS_2strip_noConflict.csv` (included). The scripts in `inputs_build/` generate the input tables. The script requires Python ≥ 3.12.

### Shared pipeline

`shared/20250519_myosin_ts_limma_PK_POI_real_longevity.ipynb` (cells 0–25) and the 15 °C / 25 °C volcano notebooks in `Fig5B_volcano/source_notebooks/` each rebuild the annotated myosin-ts peptide table (`df_annotate` / `df_final_0`) from the TMT exports and limma outputs; the panel scripts for 5B and 5C and the 5I input builder re-execute those cells programmatically. `shared/sui_pk_preamble.py` is the aging-dataset loader imported by `build_HSP16_functional_sites_from_SIP1_4YDZ.py`.

### Software

Python 3 with pandas, numpy, matplotlib, seaborn, scipy, biopython, tmtools (5I consensus sites), contourpy and Pillow (5H composite); open-source PyMOL (5H renders); UCSF ChimeraX 1.8 (5D); PANTHER web service (5F GO enrichment, Fisher's exact test with FDR); AlphaFold2 models (AF-P02566-F1 for UNC-54; proteome-wide residue depth for 5E).
