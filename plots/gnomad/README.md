# Population-frequency analysis

These scripts analyze SGCA missense-variant frequencies in gnomAD v4 and generate summary tables and the population-frequency figure.

Input: `sgca_mls.tsv` in the repository root.

Run from the repository root:

```bash
Rscript plots/gnomad/population_assessment.r --input sgca_mls.tsv --output plots/gnomad/SGCA_population_summary.tsv
Rscript plots/gnomad/population_expected_recessive.r --input sgca_mls.tsv --output plots/gnomad/SGCA_recessive_exposure_summary.tsv
Rscript plots/gnomad/population_max_plp_af.r --input sgca_mls.tsv --output plots/gnomad/FigureS4C_population_af.pdf
```

Requires R and the packages used by the scripts, including `argparse`, `ggplot2`, `dplyr`, `scales`, and `RColorBrewer`.
