#!/usr/bin/env bash
# Step 3 - Define the MASP-2 reference pocket from the prepared MASP-2/inhibitor complex.
#
# Input   data/prepared/MASP2/run1/        prepared reference complex from step 2
#         data/prepared/CHYMOTRYPSIN/run1/ sequence of chymotrypsin for the chymotrypsin numbering labels
#         config/pockets/default.yaml      cutoffs and interaction criteria
# Output  data/pockets/MASP2/pocket_reference.yaml   the reference residues (input of steps 4 and 5)
#         data/pockets/MASP2/                         interactions, pocket residues and atoms, pocket structure
#         reports/pockets/MASP2/masp2_pocket_report.md
# Needs   Schrödinger, a few minutes
set -euo pipefail
cd "$(dirname "$0")/.."

protease-pockets "$@" pocket --run run1
