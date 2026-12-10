# Age-altered collision-interface subunits on the human collided disome (PDB 7QVP)

Interface definition (from the literature):
- Juszkiewicz et al. 2018 Mol Cell — interface 1: eS1, uS11, eS26, eS28 (leading/stalled) vs uS4 + 18S h16 (colliding); interface 2: RACK1 (leading) vs uS3, uS10, eS10 (colliding).
- Ikeuchi et al. 2019 EMBO J — head-to-head: RACK1 + uS3 (leading) vs RACK1 + uS10 (colliding); body-to-body: eS7, eS27 (leading) vs ES6c; platform: eS17 (leading) vs uS2, eS21 (colliding); 60S–40S: eL27 (leading) vs ES6b, ES31L vs eS4 (colliding).

7QVP chain convention (verified from tRNA states and 40S/60S centroid distances): R* = colliding 40S, S* = leading 40S, L* = leading 60S proteins, M* = colliding 60S proteins.
Pink chains = LZ, RA, RD, RE, RJ, RK, RU, RV, Rg, SB, SD, SH, SO, SR, Sa, Sb, Sc, Sg.

Age-altered = the peptide regions painted by the `ribosome_map_7QVP_<cond>.cxc` scripts (PK fraction, |log2FC| >= 1 vs wt_d1, adj. p < 0.05; purple = less PK-accessible, blue = more).
Labels are drawn only for interface subunits with >= 1 altered peptide; arrow = predominant direction (count of less- vs more-accessible regions), not uniform direction.
Age-altered regions of interface subunits are colored only on the ribosome copy engaged in the interface (RACK1 and uS3: both copies); non-interface subunits keep both copies.
wt_d9 direction detail for the head-to-head/ubiquitination-site proteins: uS10 uniformly less accessible (4 regions); uS3 4 less / 1 more (161-173); eS10 1 less (72-80) / 1 more (100-115); RACK1 5 less / 1 more (119-125). Anchor residue = altered residue nearest the camera in the front view.

wt_d9 labeled subunits (13/18): uS11 (lead), eS26 (lead), uS4 (coll), RACK1 (lead), uS3 (coll), uS10 (coll), eS10 (coll), uS3 (lead), RACK1 (coll), eS7 (lead), uS2 (coll), eS21 (coll), eL27 (lead)
wt_d9 interface subunits with no altered peptide: eS1 (lead), eS28 (lead), eS27 (lead), eS17 (lead), eS4 (coll)

Files (WT only): `ribosome_map_7QVP_wtd6_interface_age_altered.cxc` and `ribosome_map_7QVP_wtd9_interface_age_altered.cxc` (open in ChimeraX; `open 7QVP` needs network access, or edit the line to a local 7QVP.cif path),
`collision_interface_subunits_age_altered_summary.csv` (wide) and `collision_interface_subunits_age_altered_long.csv`.
