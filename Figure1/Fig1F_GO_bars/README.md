# GO enrichment bars with the proteostasis-network category (Fig 1F and Fig 4F)

The GO bar panels of Fig 1F (WT day 9 versus day 1) and Fig 4F (Q40 versus WT, day 1) are drawn by two notebooks that `run_final_PNpatched.py` executes headlessly, using `run_pn_notebooks.py` and the text substitutions in `extra_subs_PNrows.json`.

| Panel | Notebook | Output |
|---|---|---|
| Fig 1F | `Figure1/Fig1F_GO_bars/Fig1F_GO_bars_PN.ipynb` | `Fig1F_PN_GO_bar_PNpatched_10-16-26.{svg,png}` |
| Fig 4F | `Figure4/Fig4F_GO_bars_PNpatched/Fig4F_20260720_Q40_GO_PMP_PNremoved.ipynb` | `Fig4F_PN_GO_bar_PNpatched_10-16-26.{svg,png}` |

## Proteostasis-network list

The curated *C. elegans* PN list contains 2,288 genes (`DATA_DIR/summary/celegans_pn/working_ver_with_symbols.csv`; `summary/resource/celegans_pn_working_ver_with_symbols_20250331.csv` has the same content). Its most recent revision added nine small heat shock proteins (PF00011: hsp-16.1, hsp-16.11, hsp-16.2, hsp-16.20, hsp-16.21, hsp-43, sip-1, Y55F3BR.6, ZK1128.7) and five J-domain co-chaperones (PF00226: dnj-3, dnj-16, dnj-18, dnj-26, Y39C12A.9). The PN-row statistics written as literal values in the notebooks correspond to the previous revision; `extra_subs_PNrows.json` replaces them at run time with the values for the current list.

## Plotted values

| Panel | PN proteins (conformation / solubility / total) | *Protein metabolic process*, PN removed |
|---|---|---|
| Fig 1F | 443 / 130 / 139 | 164 / 161 / 163 |
| Fig 4F | 201 / 27 / 10 | 23 / 6 / 10 |

The full bar statistics are in `Figure1/Fig1F_GO_bars/PN_bar_values_1F_4F_10-16-26.csv`.

## Method

- GO enrichment was run on the PANTHER web server; the exported tables are the notebook inputs.
- PN row: one-sided Fisher's exact test against the PANTHER genome reference (20,222 genes; K = 2,288 PN genes). In Fig 1F the PN row carries the notebook's Benjamini–Hochberg scaling; in Fig 4F it is plotted with its unadjusted P value.
- *Protein metabolic process* (GO:0019538) with PN genes removed: PN genes are removed from the query and from the reference (Fig 1F: 760 non-PN reference genes; Fig 4F: non-PN fraction of the reference 0.4731). The Fig 4F notebook downloads the current EBI `goa_worm.gaf.gz` annotation at each run (downloaded 2026-10-16 for the panel).
- Gene-symbol mapping (Fig 4F): the SimpleMine table stores marc-2/3/4/6 under date-converted names ("2-Mar", …); `run_final_PNpatched.py` adds aliases so that these four PN genes map correctly.
- The runner sets mathtext to Arial and saves with `bbox_inches='tight'`; bars, colours and sizes are those of the notebooks.

`run_final_PNpatched.py` contains `<WORK_DIR>` placeholders and data paths that must be set before running.
