# MLS-SGCA Functional Score Analysis

This repository contains scripts and data for generating and analyzing functional scores from the SGCA multiplexed saturation-mutagenesis assay. The workflow is adapted from the SMuRF framework and uses DiMSum for variant-level fitness estimation.

## Main workflow

1. Prepare SGCA variant-count data by block.
2. Process replicate counts with DiMSum.
3. Normalize fitness scores using synonymous variants.
4. Assign confidence classifications and annotate variants.
5. Generate SGCA plots and downstream analyses.

## Requirements

- R 4.1.2 for score processing and plotting.
- Python 2.7.16 for the original preprocessing scripts.
- Python 3.10+ for the structural workflows.

Install the packages listed in the relevant workflow's requirements file. R scripts may require `argparse`, `ggplot2`, `dplyr`, `pROC`, and other plotting packages.

## Main files and folders

- `sgca_mls.tsv` — annotated SGCA variant table used by downstream analyses.
- `upstream/dimsum/` — variant-count preparation and DiMSum workflow.
- `plots/gnomad/` — population-frequency analyses.
- `plots/predictor/` — computational predictor comparisons.
- `plots/heatmap/` — codon-level predictor heatmap.
- `plots/structural/` — SGCA/SGCB structural analyses and visualization.

See the README in each analysis folder for inputs and run commands. Run commands from the repository root unless otherwise stated.
