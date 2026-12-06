# SGCA predictor heatmap

This script generates a four-track heatmap showing SMuRF, MAVERICK, AlphaMissense, and VESM3B scores by codon.

Input: `sgca_mls.tsv` in the repository root.

Run from the repository root:

```bash
Rscript plots/heatmap/top_predictors_heatmap.r --input sgca_mls.tsv --output plots/heatmap/FigureS4H_top_predictors_heatmap
```

The script writes PNG, PDF, and codon-level CSV outputs. Requires R, `argparse`, `ggplot2`, `dplyr`, `patchwork`, and `scales`.
