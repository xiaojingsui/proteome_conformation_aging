# Fig 1B — volcano plots

Peptide-level conformation (PK accessibility) and protein-level solubility and total-abundance volcano plots, day 6 and day 9 versus day 1, with proteostasis-network (PN) proteins highlighted.

- `Fig1B_volcano_plots_PN.ipynb` — analysis notebook (plot functions `vol_plot_peptide_pn` and `vol_plot_protein_pn`).
- `Fig1B_volcano_notebook_as_script_noalpha_vector.py` — the notebook exported as a plain script by `../helpers/run_pn_notebooks.py` with the substitutions of `extra_subs_noalpha.json`: marker and threshold-line transparency removed (alpha 1) and scatter layers written as vector paths (`rasterized=False`).
- `extra_subs_noalpha.json` — the run-time text substitutions (it also contains the PN-row substitutions used for the GO-bar notebooks, see `../Fig1F_GO_bars/`).
- `grid_2x3_capture_run.py` — runs the notebook and pickles the x/y layers of every panel (`captured_layers.pkl`).
- `make_fig1b_grid_10-16-26.py` and its two styling revisions (`12-02-26`, `12-03-26`) — build the 2 × 3 grid from `captured_layers.pkl`.

Headless run of the notebook:

```
EXTRA_SUBS=extra_subs_noalpha.json python run_pn_notebooks.py new "<notebook path relative to SCRIPTS>"
```

`SCRIPTS`, `OLD_PREFIX` and `NEW_PREFIX` at the top of `run_pn_notebooks.py` set the script and data locations.
