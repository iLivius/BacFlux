#!/bin/bash
# Stand-in databases without the GTDB folder, and a run config that names all five.
set -euo pipefail
python3 "$(dirname "$0")/../make_case_data.py" --what databases-no-gtdb config --into "$1"
