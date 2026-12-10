# Q35 day 9 structure maps and site tracks — build scripts

Scripts that compare three contrasts on HSP90 (DAF-21), TRiC (CCT-1–8), the 26S proteasome and the cytosolic ribosome: **WT day 9 / WT day 1**, **Q35 day 9 / WT day 1** and **Q35 day 9 / WT day 9** (direct contrast).

## Data and conventions

- Source: `polyq_aging_corrected_pk_limma.csv` via `sui_pk_preamble.py` (`../data_layer_fig2_structures_3comparisons_20260923/`), i.e. the same abundance-corrected PK values and limma adjusted P values as the structure notebooks.
- Significant = adj. p ≤ 0.05 and |log2| ≥ 1 (2-fold). Plotted value = protection (semi-tryptic: −log2; fully tryptic: +log2). Purple = less PK-accessible, cyan = more.
- Classes: *shared* = altered in both WT day 9 and Q35 day 9; *new* = altered in Q35 day 9 only; *lost* = altered in WT day 9 only; *direct_only* = significant only in the direct contrast.

## Counts (peptide regions; modified variants collapsed)

| Machine | WT d9 / WT d1 | Q35 d9 / WT d1 | Q35 d9 / WT d9 (peptide rows) |
|---|---|---|---|
| HSP90 (DAF-21) | 5 | 9 | 3 |
| TRiC (CCT-1–8) | 17 | 24 | 2 |
| 26S proteasome | 26 | 39 | 2 |
| cytosolic ribosome | 201 | 270 | 35 |

The proteasome set excludes RAD-23 and includes DSS-1; the ribosome set includes RPL-7A, Y37E3.8, UBQ-2 and W01D2.1.

## Files

- `write_cxc_q35.py` — writes the ChimeraX scripts `<Complex>_map_<PDB>_{wtd9_vs_wtd1,q35d9_vs_wtd1,q35d9_vs_wtd9,q35d9_novelty}.cxc`, with the same headers, colours and camera as `fig2_structures_3comparisons.py`. The novelty scripts (regions shared with WT day 9 versus Q35-only, with 3D labels on the Q35-only segments) are in `cxc_novelty_original/`.
- `q35_options.py`, `q35_track_blocks.py`, `q35_grid.py` — site-track panels for the three contrasts (modes `paired`, `overlay`, `direct` and `three`), in the format of `Figure2/helpers/lip_site_track_panel.py`.
- `render_lib.py`, `render_structs.py`, `compose_structs.py` — preview renders with open-source PyMOL that reproduce the ChimeraX camera (`view matrix camera`) of the structure notebooks. Lighting differs from ChimeraX; the figure maps were rendered in ChimeraX from the `.cxc` scripts.
- `structure_regions_3comparisons.csv` — every painted peptide × chain with worm and human coordinates, class, site and domain.

`write_cxc_q35.py`, `q35_options.py` and `render_structs.py` expect objects that were built interactively and are not included (`exp`, `P`, `TRK`, `DOM`, `LEN`, `handoff/struct_views.json`); see the Figure 6 README.
