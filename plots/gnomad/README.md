# SGCA population-frequency reviewer analyses

These scripts address the population-frequency reviewer comment. All three use the shared annotated input in `data/reviewer_response/`.

## Scripts

- `population_assessment.r` — compares the proportion of low-SMuRF (≤ −0.9) high-confidence missense variants below and above AF = 4 × 10⁻⁶ using Fisher's exact test; also fits the codon-clustered logistic model and calculates Spearman correlations.
- `population_expected_recessive.r` — estimates the AF at which one homozygote or one biallelic genotype involving a focal allele is expected in a cohort of 730,947 individuals, using an HWE approximation and the observed P/LP allele-frequency pool.
- `population_max_plp_af.r` — generates the population-frequency plot without the gray AF box and adds a vertical line at the highest observed AF among known P/LP variants (p.R77C; AF = 0.000473).

## Run from the repository root

```bash
Rscript plots/gnomad/population_assessment.r \
  --input data/reviewer_response/sgca_smurf_scores_mapped_anno_v3_syn3iqr_conf_updateClinVar_v2.tsv \
  --output plots/gnomad/SGCA_population_reviewer_summary.tsv

Rscript plots/gnomad/population_expected_recessive.r \
  --input data/reviewer_response/sgca_smurf_scores_mapped_anno_v3_syn3iqr_conf_updateClinVar_v2.tsv \
  --output plots/gnomad/SGCA_recessive_exposure_summary.tsv

Rscript plots/gnomad/population_max_plp_af.r \
  --input data/reviewer_response/sgca_smurf_scores_mapped_anno_v3_syn3iqr_conf_updateClinVar_v2.tsv \
  --output plots/gnomad/FigureS4C_population_af.pdf
```

## Reproduced outputs

- `SGCA_population_reviewer_summary.tsv`
- `SGCA_recessive_exposure_summary.tsv`
- `FigureS4C_population_af.pdf`

The population plot and recessive-exposure calculation use `Clinvar_clinical_significance` to define the observed P/LP allele pool; the structural workflow separately uses `Clinvar_clinical_significance_02062026`. The scripts retain the original thresholds, score cutoffs, HWE assumptions, and statistical calculations. Only input/output paths were made command-line configurable. The compound-heterozygote calculation is an approximation based on the observed P/LP coding-allele pool in this dataset; it is not a direct test of selection.
