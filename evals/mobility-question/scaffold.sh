#!/bin/bash
# Copy the result tables of a finished run into the case folder. BACFLUX_EVAL_HYBRID_OUTPUT names
# the run to copy from: tables, logs and the workbook only, no reads and no assembly.
set -euo pipefail
python3 "$(dirname "$0")/../make_case_data.py" --what mobility-output --into "$1"
