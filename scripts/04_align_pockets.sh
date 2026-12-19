#!/usr/bin/env bash
# Step 4 - Align the pocket of every other protease onto the MASP-2 reference pocket.
#
# Input   data/pockets/MASP2/pocket_reference.yaml  from step 3
#         data/prepared/<TARGET>/run1/              prepared structures from step 2
#         config/alignment/default.yaml             correspondence cutoff, outlier rejection
# Output  data/alignments/<TARGET>/                 residue correspondence, metrics, transform, aligned structure
#         data/alignments/*.csv                     summary metrics and 10 x 10 matrices
#         reports/comparative_analysis/phase5_alignment_report.md
# Needs   Schrödinger, a few minutes
set -euo pipefail
cd "$(dirname "$0")/.."

protease-pockets "$@" align --run run1
