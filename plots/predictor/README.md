# SGCA computational-predictor comparisons

These scripts support the revised computational-predictor comparison and the new regional analyses.

## Scripts

- `top3_regional_concordance.r` — compares MAVERICK, AlphaMissense, and VESM3B with SMuRF across the full gene, residues 1–315, and the cytoplasmic domain (316–387). Scores are converted to globally ranked damage percentiles (0 = tolerated; 1 = damaging) for the rank-error comparison.
- `maverick_scatter.r` — generates the MAVERICK versus SMuRF scatter plot (Figure 3C).
- `alphamissense_scatter.r` — generates the AlphaMissense versus SMuRF scatter plot (Figure S4F).
- `vesm3b_scatter.r` — generates the VESM3B versus SMuRF scatter plot (Figure S4G).

The existing `roc.r`, `predictor_barplot.r`, and `alphamis_cor.r` scripts are retained unchanged. In particular, `roc.r` has not been modified as requested. The original workflow uses AF > 1.4e-5 and the original functional-score column; it does not implement the revised manuscript's AF > 1e-5 / ten-predictor ROC definition. No ROC results were recalibrated in this update.

## Run from the repository root

```bash
Rscript plots/predictor/top3_regional_concordance.r \
  --input data/reviewer_response/sgca_smurf_scores_mapped_anno_v3_syn3iqr_conf_updateClinVar_v2.tsv \
  --output plots/predictor/SGCA_top3_region_summary.tsv

Rscript plots/predictor/maverick_scatter.r \
  --input data/reviewer_response/sgca_smurf_scores_mapped_anno_v3_syn3iqr_conf_updateClinVar_v2.tsv \
  --output plots/predictor/Figure3C_MAVERICK_scatter.png

Rscript plots/predictor/alphamissense_scatter.r \
  --input data/reviewer_response/sgca_smurf_scores_mapped_anno_v3_syn3iqr_conf_updateClinVar_v2.tsv \
  --output plots/predictor/FigureS4F_AlphaMissense_scatter.png

Rscript plots/predictor/vesm3b_scatter.r \
  --input data/reviewer_response/sgca_smurf_scores_mapped_anno_v3_syn3iqr_conf_updateClinVar_v2.tsv \
  --output plots/predictor/FigureS4G_VESM3B_scatter.png
```

The scatter scripts retain the original variant filters, domain boundaries, point styling, score axes, regression fits, and correlation calculations. Only the input and output paths were made configurable.

The regional script uses the same complete high-confidence missense variant set across all three predictors. Predictor and SMuRF values are oriented so that higher percentile ranks indicate greater damage. Percentile ranks are calculated globally before regional summaries are generated. The reported Spearman values are signed correlations on the damage-oriented scales (all positive in this dataset).

## Outputs

The commands above generate the three figure PNGs and regional summary TSV. The supplied regional summary is retained for comparison. Run the R plotting scripts to generate the figures; substitute renders are not included. The existing Figure 3D barplot script does not include VESM3B or EVE. The source for the revised Figure 3D/S4E all-predictor comparisons was not supplied; those updated computations are not reproduced here.
