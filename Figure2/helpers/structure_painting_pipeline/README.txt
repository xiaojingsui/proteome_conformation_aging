fig2_structures_3comparisons_20260923
=====================================
Structure painting on the Figure 2 structures (7QVP collided ribosome, 7KRJ HSP90, 7TTT TRiC, 6MSE 26S proteasome)
for three comparisons, all referenced to wild-type day 1:
  wtd6_vs_wtd1, q35d6_vs_wtd1, q35d1_vs_wtd1

Run:   cd "<this folder>" && python fig2_structures_3comparisons.py
       (needs pandas, numpy, scipy, statsmodels, scikit-learn, matplotlib_venn, biopython, requests;
        network access to data.rcsb.org and rest.uniprot.org; uniprot_cache.json makes reruns fast)

Files:
  sui_pk_preamble.py                  cells 0-23 of the 20260626 *_structure.ipynb notebooks -> df_final
  fig2_structures_3comparisons.py     chain mapping + worm->human alignment + .cxc writer (3 comparisons x 4 complexes)
  output/<Complex>_map_<PDB>_<comparison>.cxc             open in ChimeraX (File > Open); export image from there
  output/<Complex>_<PDB>_<comparison>_mapped_peptides.csv  the painted peptides with worm/human coordinates and colour
  output/summary_counts.csv                                 painted-region counts per complex x comparison

Colour: purple = decreased PK accessibility, #00aeef (blue) = increased PK accessibility. Thresholds adj p<=0.05, >=2-fold.
Deviation from 20260626 ribosome notebook: gene spellings rpl-7A and Y37E3.8 corrected (RPL7A, RPL27A now painted).
