#!/usr/bin/env bash
# Germline bleedthrough vs artefact in tumour-only somatic calls.
# Usage: DATA_DIR=/path/to/pipeline/out bash run_all.sh
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
source ./config.sh
bash 01_extract_keys.sh
python3 02_classify_smallvar.py
python3 03_classify_sv.py
echo ""
echo "Results in $OUTDIR/"
