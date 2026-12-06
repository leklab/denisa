# SGCB DMS mapping to rabbit 9C3C

This workflow maps the published SGCB deep-mutational-scanning scores from Li et al. (2023; JCI168156, Table S2) to rabbit SGCB chain `/b` in the experimentally determined 9C3C dystrophin–glycoprotein complex.

## Inputs

The workflow reuses the shared files in `../sgca_sgcb_cdhl_funnel/inputs/`:

- `JCI168156.sdt1-6.xlsx`
- `9C3C.cif`

## Run

From this directory:

```bash
python3 -m pip install -r requirements.txt
bash run_mapping.sh
```

On Windows, run `run_mapping.bat`.

The script writes the residue-level attribute file, mapped variant and position tables, and mapping QC to `results/`. The included `mean_score_sgcb_rabbit_9C3C.defattr` is the output used for the structural visualization.

## ChimeraX visualization

The original interactive commands are in `ChimeraX_commands.txt` (repository-relative paths; run from the repository root). The original SGCA rabbit attribute is included as `results/mean_score_sgca_rabbit.defattr`. Its legacy comment refers to FKRP, its residue selectors are unqualified, and it contains zero placeholders for positions without high-confidence missense measurements and a repeated terminal residue. It is a historical visualization input, not used for statistical analysis. The commands color SGCA chain `/a` and SGCB chain `/b` using the original separate palettes. Manual arrow and label placement is required. Lower published `Functional_Score` values indicate poorer SGCB function; this assay's scale is not numerically interchangeable with SGCA SMuRF.

The final structural visualization is `../SGCB_mean_score_with_SG_partners_9c3c.png`. The ChimeraX session file from the original working environment is intentionally not included because it contains machine-specific absolute paths; the structure, original attribute files, and commands are the portable inputs. The exact camera and manual label/arrow placement were not replayed in ChimeraX; the supplied final PNG is retained unchanged.
