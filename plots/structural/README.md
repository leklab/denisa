# Structural reviewer-response analyses

This folder contains the structural analyses and visualization assets retained for the SGCA reviewer response.

## Contents

- `sgca_sgcb_cdhl_funnel/` — 9C3C contact/RSA analysis, SGCA CDHL comparisons, ClinVar position-level comparison, SGCB interface DMS comparison, within-CDHL sensitivity analysis, and B-factor context.
- `sgcb_dms_mapping/` — generator for the SGCB DMS residue-attribute file used to color chain `/b` in ChimeraX.
- `SGCB_mean_score_with_SG_partners_9c3c.png` — final structural visualization, with SGCB shown using its own DMS-derived color scale.
- `SGCB_color_scale_legend.pdf` — SGCB score color-scale legend.

## Reproducibility

Run the funnel analysis using `sgca_sgcb_cdhl_funnel/run_analysis.sh` (or `.bat`). Run the SGCB attribute generator using `sgcb_dms_mapping/run_mapping.sh` (or `.bat`). The funnel uses the shared SGCA annotated score table in `data/reviewer_response/`; both workflows use the structural/DMS inputs in the funnel folder. To regenerate the SGCB legend from the repository root, run `Rscript plots/structural/sgcb_scale.r --output plots/structural/SGCB_color_scale_legend`.

The structural analyses use rabbit PDB 9C3C. SGCA SMuRF and SGCB DMS scores come from different assays and must not be interpreted as a common numeric scale. The README in each subfolder documents definitions, limitations, and output files.
