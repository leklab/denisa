#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python3 make_sgcb_9c3c_defattr.py \
  --xlsx ../sgca_sgcb_cdhl_funnel/inputs/JCI168156.sdt1-6.xlsx \
  --cif ../sgca_sgcb_cdhl_funnel/inputs/9C3C.cif \
  --out results
