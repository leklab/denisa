# Reviewer-response SGCA annotation input

`sgca_smurf_scores_mapped_anno_v3_syn3iqr_conf_updateClinVar_v2.tsv` is the annotated SGCA variant table used by the reviewer-response population, predictor, and structural analyses added to DeniSa.

The file is stored once and is shared by the scripts in `plots/gnomad/`, `plots/predictor/`, `plots/heatmap/`, and `plots/structural/`.

The table contains SMuRF scores and confidence calls, gnomAD v4 exome allele frequencies, ClinVar annotations (including the `Clinvar_clinical_significance_02062026` snapshot), and computational predictor scores. The original `sgca_mls.tsv` in the repository is retained unchanged.

Do not replace this file with `sgca_mls.tsv` when reproducing the reviewer-response analyses: the updated annotation columns and predictor fields are required.
