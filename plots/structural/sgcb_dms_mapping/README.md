# SGCB DMS mapping

This workflow maps published SGCB functional scores from Li et al. (2023) to chain `/b` of the rabbit 9C3C structure.

Inputs are shared with `../sgca_sgcb_cdhl_funnel/inputs/`:
- `JCI168156.sdt1-6.xlsx`
- `9C3C.cif`

Install dependencies and run from the repository root:

```bash
python3 -m pip install -r plots/structural/sgcb_dms_mapping/requirements.txt
bash plots/structural/sgcb_dms_mapping/run_mapping.sh
```

The residue-level ChimeraX attribute file and quality-control output are written to `results/`.
