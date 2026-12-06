# SGCA/SGCB interface analysis

This workflow maps SGCA SMuRF and published SGCB DMS scores onto the rabbit 9C3C structure and compares interface and exposed non-contact positions.

Inputs:
- `../../../sgca_mls.tsv` — annotated SGCA variant table in the repository root.
- `inputs/9C3C.cif` — rabbit 9C3C structure.
- The SGCB score tables and source workbook in `inputs/`.

Install dependencies from the repository root:

```bash
python3 -m pip install -r plots/structural/sgca_sgcb_cdhl_funnel/requirements.txt
```

Run from the repository root:

```bash
python3 plots/structural/sgca_sgcb_cdhl_funnel/01_analyze_and_plot.py \
  --cif plots/structural/sgca_sgcb_cdhl_funnel/inputs/9C3C.cif \
  --sgca sgca_mls.tsv \
  --sgcb-variants plots/structural/sgca_sgcb_cdhl_funnel/inputs/SGCB_variant_scores.tsv \
  --sgcb-means plots/structural/sgca_sgcb_cdhl_funnel/inputs/SGCB_rabbit_position_means.tsv \
  --sgcb-xlsx plots/structural/sgca_sgcb_cdhl_funnel/inputs/JCI168156.sdt1-6.xlsx \
  --out plots/structural/sgca_sgcb_cdhl_funnel
```

The workflow writes result tables to `results/` and figures to `plots/`. Contacts use a 5 Å heavy-atom cutoff; solvent exposure is defined as RSA ≥ 0.25. The within-domain sensitivity analysis is included. SGCA and SGCB scores are not directly interchangeable.
