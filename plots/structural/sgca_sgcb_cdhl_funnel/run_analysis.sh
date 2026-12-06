#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python3 01_analyze_and_plot.py \
  --cif inputs/9C3C.cif \
  --sgca ../../../sgca_mls.tsv \
  --sgcb-variants inputs/SGCB_variant_scores.tsv \
  --sgcb-means inputs/SGCB_rabbit_position_means.tsv \
  --sgcb-xlsx inputs/JCI168156.sdt1-6.xlsx \
  --out .
