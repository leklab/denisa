# SGCA/SGCB structural-interface reviewer analysis

This workflow uses the experimentally determined rabbit dystrophin–glycoprotein complex (PDB 9C3C) to map SGCA SMuRF scores and published SGCB DMS scores onto the assembled sarcoglycan complex.

## Structural definitions

- Protein chains: SGCA `/a`, SGCB `/b`, SGCD `/d`, and SGCG `/g`.
- Inter-subunit contact: at least one non-hydrogen atom pair within 5.0 Å; internal contacts within the focal chain are excluded.
- Solvent exposure: isolated-chain relative solvent accessibility (RSA) ≥ 0.25.
- SGCA contact funnel: 52 contact residues, 49 contact residues with RSA ≥ 0.25, and 12 CDHL residues selected for the primary residue-level comparison.
- SGCA control: 158 exposed non-contact positions, of which 156 have SMuRF scores.
- SGCB comparison: 210 exposed contact positions versus 31 exposed non-contact positions, of which 30 have DMS scores.

The SGCA CDHL interface positions are rabbit/human positions 63, 68, 69, 70, 71, 74, 106, 108, 110, 111, 113, and 115. The CDHL focus is a conservative structural choice based on the deposited structural context and B-factor comparison, not a validated B-factor cutoff.

## Functional-score summaries and statistics

SGCA scores are averaged per residue across high-confidence missense SNV records. SGCB scores are averaged per human position across available numeric `Functional_Score` values from Li et al. (2023), Table S2. Missing scores are not imputed as zero. SGCA SMuRF and SGCB DMS values come from different assays and are not numerically interchangeable.

Primary score comparisons use two-sided Wilcoxon rank-sum tests. ClinVar comparisons use Fisher's exact tests on unique residue positions with at least one P/LP missense annotation. These tests are exploratory and unadjusted for residue clustering, domain, or selection bias. The within-CDHL sensitivity comparison is included because the global exposed-control comparison may also reflect domain context.

## Inputs

- `inputs/9C3C.cif` — rabbit experimental structure.
- `inputs/SGCB_variant_scores.tsv` and `inputs/SGCB_rabbit_position_means.tsv` — mapped SGCB DMS data.
- `inputs/JCI168156.sdt1-6.xlsx` — published SGCB DMS source workbook.
- `../../../data/reviewer_response/sgca_smurf_scores_mapped_anno_v3_syn3iqr_conf_updateClinVar_v2.tsv` — shared annotated SGCA input.

## Run

Install dependencies:

```bash
python3 -m pip install -r requirements.txt
```

From this directory, run:

```bash
bash run_analysis.sh
```

On Windows, run `run_analysis.bat`. The Python analysis script is retained unchanged; only the runner's SGCA input path was updated to use the shared repository data file.

## Included reviewer-response outputs

- `results/01_SMURF_primary.tsv` — SGCA and SGCB primary score comparisons.
- `results/02_ClinVar_primary.tsv` — primary ClinVar position-level comparisons.
- `results/03_SMURF_sensitivity.tsv` — within-CDHL SGCA and conserved-WT SGCB sensitivity comparisons.
- `results/04_ClinVar_sensitivity.tsv` — ClinVar sensitivity comparisons.
- `results/05_SGCA_structural_funnel.tsv` — contact/RSA funnel and regional B-factor summary.
- `results/08b_CDHL_12_PI_review.tsv` — residue-level details for the 12 CDHL positions.
- `results/15_quality_control.txt` — key counts and input SHA-256 checks.
- `plots/01_SGCA_52_to_49_to_12.pdf`
- `plots/02_SGCA_CDHL_vs_exposed_noncontact.pdf`
- `plots/03_SGCA_CDHL_ClinVar_PLP.pdf`
- `plots/04_SGCB_contacts_vs_exposed_noncontact.pdf`
- `plots/06_SGCA_CDHL_within_domain_sensitivity.pdf`
- `plots/09_SGCA_two_sided_Bfactor_regions.pdf`

The analysis script also creates additional diagnostic outputs when rerun. Those exploratory outputs are not included in this reviewer-response package.

## Interpretation

The structural mapping identifies SGCA variants at sarcoglycan interfaces, but neither the structural contact definition nor the membrane-localization and SGCB DMS assays directly measures binding. The results should therefore be interpreted as interface-proximity and functional-score comparisons, not direct evidence of disrupted protein binding.

## Reference

Li et al. (2023), *Journal of Clinical Investigation*, DOI: 10.1172/JCI168156.
