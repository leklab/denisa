# Predictor comparison

These scripts compare SGCA SMuRF scores with MAVERICK, AlphaMissense, and VESM3B.

Input: `sgca_mls.tsv` in the repository root.

Run from the repository root:

```bash
Rscript plots/predictor/top3_regional_concordance.r --input sgca_mls.tsv --output plots/predictor/SGCA_top3_region_summary.tsv
Rscript plots/predictor/maverick_scatter.r --input sgca_mls.tsv --output plots/predictor/Figure3C_MAVERICK_scatter.png
Rscript plots/predictor/alphamissense_scatter.r --input sgca_mls.tsv --output plots/predictor/FigureS4F_AlphaMissense_scatter.png
Rscript plots/predictor/vesm3b_scatter.r --input sgca_mls.tsv --output plots/predictor/FigureS4G_VESM3B_scatter.png
```

Requires R, `argparse`, and `ggplot2`.
