# Fig 6E — ChimeraX scripts and colour palette

The four `.cxc` scripts in this folder regenerate the structure maps of panel 6E (HSP90 on 7KRJ, TRiC on 7TTT, 26S proteasome on 6MSE, collided disome on 7QVP; Q35 day 9 versus WT day 1). They are the scripts written by `../q35d9_options_9-25-26/write_cxc_q35.py` (kept in `../q35d9_options_9-25-26/cxc_novelty_original/`) with the class colours set to the palette below.

| Class | Colour | Hex |
|---|---|---|
| also altered in WT day 9, less accessible | purple | #7B3294 |
| also altered in WT day 9, more accessible | cyan | #00AEEF |
| Q35 day 9 only, less accessible | red | #D7301F |
| Q35 day 9 only, more accessible | gold | #E69F00 |

Cool colours mark regions that are also altered in WT day 9 and warm colours regions altered only in Q35 day 9; within each pair the darker colour marks decreased accessibility. Smallest pairwise CIEDE2000 colour difference among the four classes: 35 (normal vision), 21 (deuteranopia), 31 (protanopia) and 26 (tritanopia), from colour-vision-deficiency simulations with colorspacious (Machado et al. 2009).

In the proteasome script the substrate spheres are dark grey (#404040) so that they are not confused with the red class. Gold appears on the ribosome map only.
