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

## Figure scripts

Paths are relative to the repository root. Only panels with identifiable scripts are listed; some scripts generate related or earlier versions of the figures.

### Main figures

| Figure | Script path | Description |
| --- | --- | --- |
| 2A | `plots/variant_class/variant_type.r` | Variant-class scores; original script includes all confidence classes. |
| 2D | `plots/variant_class/nonsense_SGCA_1D_structure.r` | High-confidence nonsense variants. |
| 2E | `plots/nonsense_library/01_run_pipeline.sh` | Nonsense-library score generation; not the final heatmap. |
| 3A | `plots/clinvar/clinvar.r` | Related ClinVar violin plot; restricted to residues 1–316. |
| 3B | `plots/predictor/roc.r` | Original ROC threshold and predictor set. |
| 3C | `plots/predictor/maverick_scatter.r` | MAVERICK scatterplot. |
| 3D | `plots/predictor/predictor_barplot.r` | Original predictor set. |
| 4A | `plots/structural/sgcb_dms_mapping/ChimeraX_commands.txt` | Structural coloring and manual visualization steps. |
| 4B | `plots/heatmap/1d_heatmap.r` | Linear missense heatmap; original plot without domain labels. |
| 4C–D | `plots/domain/domains_boxplot.r` | Missense and synonymous scores by domain. |
| 4E | `plots/heatmap/2d_heatmap.r` | Physicochemical substitution heatmap. |
| 5A–D | `plots/clinical/SGCA_violinV6_STATS_python.py` | Clinical phenotype analyses. |

### Supplementary figures

| Figure | Script path | Description |
| --- | --- | --- |
| S2E | `plots/variant_class/variant_type.r` | All-variant score distributions. |
| S4A | `plots/clinvar/clinvar.r` | ClinVar violin plot for residues 1–316. |
| S4C | `plots/gnomad/population_max_plp_af.r` | Population allele-frequency plot. |
| S4F | `plots/predictor/alphamissense_scatter.r` | AlphaMissense scatterplot. |
| S4G | `plots/predictor/vesm3b_scatter.r` | VESM3B scatterplot. |
| S4H | `plots/heatmap/top_predictors_heatmap.r` | Four-track predictor heatmap. |
| S6A, C–F | `plots/clinical/SGCA_correlation_python_XY.py` | Clinical correlations. |
| S6B | `plots/clinical/SGCA_violinV6_STATS_python.py` | Sex-stratified disease severity. |

## Additional analyses

- Population-frequency assessment: `plots/gnomad/population_assessment.r`
- Expected recessive genotypes: `plots/gnomad/population_expected_recessive.r`
- Regional predictor concordance: `plots/predictor/top3_regional_concordance.r`
- SGCA/SGCB structural interaction analysis: `plots/structural/sgca_sgcb_cdhl_funnel/01_analyze_and_plot.py`
- SGCB structural mapping: `plots/structural/sgcb_dms_mapping/make_sgcb_9c3c_defattr.py`
- SGCB color scale: `plots/structural/sgcb_scale.r`
