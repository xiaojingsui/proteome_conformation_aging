# Figure 7 — Loss of proteostasis is the predominant hallmark of aging in the conformationally altered proteome

Code and value tables for the two computational panels of main Figure 7.

## Panel → source

| Panel | Description | Source file(s) | Key inputs |
|---|---|---|---|
| 7A | Hallmarks-of-aging wheel: day 9 conformationally altered proteins assigned to the 12 hallmarks (López-Otín 2023); circle area ∝ n; red = enriched versus the quantified proteome (loss of proteostasis = curated PN list, 443 proteins), grey = not enriched, open circles = n < 3 | `Fig7AB_hallmarks_from_values.py` (draws A and B from `values/Fig7_hallmarks_conformation_values.csv`); PN count: `upstream_PN_count/20260209_polyQ_aging_Python_pel_wt_d9_impute_Limma_D169-PK_PN.ipynb` run through `upstream_PN_count/run_pn_notebooks.py` (+ `extra_subs_PNrows.json`) | LiP (PK) limma table `DATA_DIR/dec_19_21/pel_modify_limma_impute_wtday9_adding_polyq_aging_to_wt_d1/from_limma/polyq_aging_corrected_pk_limma.csv`; TMT protein/peptide tables `dec_19_21/Original/`; PN list `DATA_DIR/summary/celegans_pn/working_ver_with_symbols.csv`; thresholds \|log2FC\| ≥ 1 (`fc_thres_pk = 2`), adj. p < 0.05, WT d9 vs d1 → 1,754 altered of 5,252 quantified proteins; 443 PN of 1,220 PN quantified |
| 7B | Fold enrichment of each hallmark among age-altered proteins versus the quantified proteome (dashed line = 1); dot size = n altered; red = enriched (one-sided Fisher's exact test, FDR < 0.05), grey = not enriched | `Fig7AB_hallmarks_from_values.py` (panel B with a continuous −log10(adj-p) colour scale); `Fig7B_Fig1style_driver.py` + `Fig7B_panel_functions.py` (`build7B`; two-state red/grey fill) | `values/Fig7_hallmarks_conformation_values.csv` (same values as `values/Fig7B_hallmarks_Fig1style_values.csv`) |

## Folder contents

- `Fig7AB_hallmarks_from_values.py` — draws panels A and B from the values table, with the hub-and-spoke geometry of `related_hallmark_analyses/make_hallmark_wheel_svg.py`; output `Fig7AB_hallmarks.{svg,pdf,png}` (included). Text positions may differ slightly from the final panel.
- `Fig7B_Fig1style_driver.py`, `Fig7B_panel_functions.py` — panel B with a two-state fill (red = enriched, FDR < 0.05; grey = not enriched; open circles = n < 3); output `Fig7B_hallmarks_Fig1style.{svg,pdf}` (included; 4.72 × 3.00 in). `Fig7B_panel_functions.py` also contains `go_bars`, used for Fig 3F and 6D.
- `values/Fig7_hallmarks_conformation_values.csv` — the 12 hallmark rows (n_altered, fold_enrichment, significance, labels).
- `values/Fig7B_hallmarks_Fig1style_values.csv` — the same values with the columns used by the two-state version.
- `upstream_PN_count/20260209_polyQ_aging_Python_pel_wt_d9_impute_Limma_D169-PK_PN.ipynb` — WT aging LiP pipeline (limma output → significant proteins at day 6 and day 9 → PN annotation → PN enrichment). With the current PN list it gives 1,754 altered of 5,252 quantified proteins, 443 of them PN.
- `upstream_PN_count/run_pn_notebooks.py`, `extra_subs_PNrows.json` — headless runner for the PN-count notebooks (path redirection, PN-list selection and substitution of the PN-row statistics).
- `related_hallmark_analyses/` — earlier exploratory hallmark analyses, which use different gene-set definitions and give different counts from the panel: `20260604_PK_GO_complete_bp_added_pn_aging_hallmark.ipynb` (GO-term proxies, bar chart), `build_hallmarks.py` / `analyze_hallmarks.py` / `hallmark_definitions.csv` (GO-proxy hallmark gene sets with hypergeometric enrichment and Benjamini–Hochberg correction) and `make_hallmark_wheel_svg.py` / `edit_fig7_wheel.py` (editable-text redraw of the wheel).

## Notes

1. Both panels are computational; there are no image or schematic panels in Figure 7.
2. The plotting scripts read the hallmark counts and fold enrichments from `values/Fig7_hallmarks_conformation_values.csv`. Of these, the loss-of-proteostasis (PN) row is computed by the notebook in `upstream_PN_count/`.
3. The notebook uses an older spelling of the data path; `run_pn_notebooks.py` rewrites it (`OLD_PREFIX` → `NEW_PREFIX`). Set both to the location of the data tables. The notebook is self-contained: its helper functions (`protein_id_cleanup`, `change_col_name`, `peptide_sele_sig_fc`) are defined in cell 1.
