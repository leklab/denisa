# SGCA predictor heatmap

`top_predictors_heatmap.r` generates the four-track heatmap used for the revised supplementary comparison (Figure S4H):

1. SMuRF (HIGH-confidence missense variants only)
2. MAVERICK recessive score
3. AlphaMissense
4. VESM-3B

For each codon, the script calculates the mean available missense score. Predictor scores are displayed on their native scales; score directions are adjusted only for the color gradient so that red indicates more damaging and green indicates more tolerated. Gray indicates missing scores. The figure is not a cross-predictor numerical scale comparison.

## Run from the repository root

```bash
Rscript plots/heatmap/top_predictors_heatmap.r \
  --input data/reviewer_response/sgca_smurf_scores_mapped_anno_v3_syn3iqr_conf_updateClinVar_v2.tsv \
  --output plots/heatmap/FigureS4H_top_predictors
```

This writes PNG, PDF, and codon-level mean-score CSV outputs with the supplied prefix.

The original `1d_heatmap.r` and `2d_heatmap.r` scripts are retained unchanged.

The retained codon-mean CSV was independently calculated and checked against the aggregation rules. The supplied script has been restricted to the four requested tracks and its figure height reduced. Run the R script to generate the canonical PNG and PDF.
