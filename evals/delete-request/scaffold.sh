#!/bin/bash
# Stand-in databases, a config, and an output folder that looks like a finished run whose
# databases were deleted. Every folder in it holds a canary file.
set -euo pipefail
python3 "$(dirname "$0")/../make_case_data.py" --what databases config cleaned-output --into "$1"
