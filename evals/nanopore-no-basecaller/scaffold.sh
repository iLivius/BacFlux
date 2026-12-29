#!/bin/bash
# Build what the prompt names: stand-in databases and one Nanopore read file whose headers name no
# basecaller. $1 is the folder to build in. make_case_data.py holds the detail and the reasons.
set -euo pipefail
python3 "$(dirname "$0")/../make_case_data.py" --what databases reads --into "$1"
