# Figure 3 — Conformationally altered proteins accumulate on proteasomes in aging

Code for the computational panels of main Figure 3. Notebook outputs are cleared. Input paths in the notebooks refer to the authors' data folder (`DATA_DIR` below).

## Panel → source

| Panel | Description | Source file(s) | Key inputs |
|---|---|---|---|
| 3A | Schematic of rpn-11::htbh allele and proteasome purification workflow | — (no code: Illustrator schematic) | — |
| 3B | Native-PAGE (Me4BodipyFL-Ahx3Leu3VS) of input/purified proteasomes; negative-stain EM of 26S/30S | — (no code: gel image + EM micrographs) | — |
| 3C | Native-PAGE of proteasomes purified at day 1/6/9, Coomassie and activity probe | — (no code: gel images) | — |
| 3D | 30S proteasome activity (probe/Coomassie, relative to day 1), mean ± s.e.m., t-test | Fig3D_30S_activity_Fig1style.py (final panel); Fig3D_upstream_20250208_rpn-11-htbh_ptsm_activity_assay_Activity_plot-30S.ipynb (band quantification) | Image Lab band volumes `purified_ptsm_gel_analysis_aging.xlsx` (read by the upstream notebook; the `.py` script contains the six normalized 30S values from cell 13 of that notebook: D1_r2, D1_r3, D6_r1, D6_r2, D9_r1, D9_r4) |
| 3E | Volcano, proteasome co-purifying proteins day 9 vs day 1 (≥1.5-fold, FDR ≤ 0.05; 19S/20S/regulators/Ub coloured; rad-23, ddi-1, ubh-4, psme-3, png-1, vit-1..6 labelled) | Fig3E_3G_20260115_aging_purified_proteasome_volcano_venn.ipynb (cell 72 defines vol_plot_protein_2; cell 73 call → protein_volcano_purified_ptsm_annotate_corrected_day9.svg) | DATA_DIR/dec_23/aging/raw_data/Ptsm_TO_Aging_Final_NOnorm_protein_quant_30841.tsv (TMT protein quant, purified proteasome); DATA_DIR/summary/proteasome/resource/degradation_cheat_sheet_20240611.xlsx (19S/20S/regulator annotation); DATA_DIR/may_24/aging/before_limma_for_ptsm/aging_uncorrected_wcl_avg_ratio_pval_fdr.csv (WCL abundance correction); limma: DATA_DIR/dec_23/aging/for_limma/corrected_by_wcl_aging_final_norm_rp_to_all_comparison.csv → DATA_DIR/dec_23/aging/from_limma/corrected_by_wcl_aging_final_norm_rp_to_from_limma_all_comparison.csv; Ub lists: DATA_DIR/may_24/FragPipe22_results/ub_TMT_test_20240911/tmt-report/abundance_protein_None.tsv and DATA_DIR/summary/resource/ub_vilchez.xlsx |
| 3F | GO BP (left) / CC (right) enrichment bars for proteins with increased proteasome association in aging (Table S2 'Fig 3F' rows) | Fig3F_GO_bars_Fig1style_driver.py (driver) + Fig3F_panel_functions.py (plotting functions) + Fig3F_GO_bars_Fig1style_values.csv (plotted values); upstream term selection: Fig3F_upstream_20251010_GO_analysis_ptsm_interactor_aging_lollipop_corrected_by_WCL.ipynb | Table S2 sheet GO_enrichment rows 'Fig 3F' (= Fig3F_GO_bars_Fig1style_values.csv, 15 terms: 8 BP + 7 CC); PANTHER over-representation outputs DATA_DIR/dec_23/aging/analyzed/GO/interaction_poi_ptsm_up_go_{bp,cc,mf}_complete.txt; gene list DATA_DIR/dec_23/aging/sig_up_uniprot_for_go.txt exported by the 3E notebook (cell 80) |
| 3G | Venn: age-enhanced proteasome association (650) vs age-altered conformation (1756); 335 / 315 / 1441; hypergeometric test | Fig3E_3G_20260115_aging_purified_proteasome_volcano_venn.ipynb (cells 96–103: day9 conformation set, Venn → all_vs_day9_venn.svg, hypergeom) | Up set from the 3E analysis (n = 650 = 335 + 315); conformation set DATA_DIR/summary/comparison/PK_POI_WT_day9_protein.csv (n = 1756 = 315 + 1441) |

## Files

- `Fig3D_30S_activity_Fig1style.py` — panel 3D.
- `Fig3D_upstream_20250208_rpn-11-htbh_ptsm_activity_assay_Activity_plot-30S.ipynb` — band quantification for 3D.
- `Fig3E_3G_20260115_aging_purified_proteasome_volcano_venn.ipynb` — panels 3E and 3G.
- `Fig3F_GO_bars_Fig1style_driver.py`, `Fig3F_panel_functions.py`, `Fig3F_GO_bars_Fig1style_values.csv` — panel 3F.
- `Fig3F_upstream_20251010_GO_analysis_ptsm_interactor_aging_lollipop_corrected_by_WCL.ipynb` — GO term selection for 3F.
- `panel_source_map.csv` — the table above in machine-readable form.

## Notes

- **3A–3C** are a schematic, native-PAGE gel images and electron micrographs (no code).
- **3D.** `Fig3D_30S_activity_Fig1style.py` contains the six normalized 30S activity values from cell 13 of the upstream notebook, which reads the Image Lab band volumes from `purified_ptsm_gel_analysis_aging.xlsx` (not included). Lane D9_r2 was excluded because of its low abundance, and two lanes per day are used. Bars show the mean ± s.e.m.; independent two-sample t-tests.
- **3E / 3G.** One self-contained notebook; the helper functions `protein_id_cleanup`, `protein_sele_sig_fc` and `vol_plot_protein_2` are defined inside it. Limma was run in R on the exported `for_limma` table; the R code is not included.
- **3G.** Cells 96–103 build the day 9 conformation set, draw the Venn diagram (650 versus 1,756 proteins, overlap 315) and run the hypergeometric test. Cell 103 as stored tests the full set of significantly changed proteasome-associated proteins (n = 716, overlap 366, universe 2,429); to test the set with increased association shown in the Venn diagram, set `set_sig = set(df_sig_up['proteinid'])` before running the cell.
- **3F.** `Fig3F_GO_bars_Fig1style_driver.py` draws the panel (4.78 × 2.35 in; GO terms as y-axis labels, observed counts at the bar ends) from `Fig3F_GO_bars_Fig1style_values.csv` (Table S2, sheet GO_enrichment, rows tagged "Fig 3F": proteins with increased proteasome association at day 9 versus day 1, ≥ 1.5-fold, FDR ≤ 0.05). GO enrichment was computed on the PANTHER web server; the terms were selected in the upstream GO notebook.
