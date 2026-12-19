#!/usr/bin/env bash
# Step 1 - Define the proteins and select one crystal structure per protein.
#
# Input   config/targets.yaml               the ten proteases; reference_target = MASP2
#         config/selection.yaml             thresholds, sub-score weights and anchor points of the score
#         config/curation/*.yaml            curated literature evidence and the approved structure per protease
# Output  data/selected/<TARGET>/<PDB>.cif  the approved structures (input of step 2)
#         data/selected/selection_manifest.yaml
#         reports/structure_selection/      all candidates, every sub-score, the ranked proposal
# Needs   internet (UniProt, RCSB PDB, PDBe, ChEMBL, BindingDB, openFDA, ClinicalTrials.gov); no Schrödinger;
#         ~30-60 min on the first run (mostly the evidence queries), seconds when resumed
#
# Usage   scripts/01_select_structures.sh            resumable: finished steps are skipped
#         scripts/01_select_structures.sh --force    recompute every step
set -euo pipefail
cd "$(dirname "$0")/.."

# targets -> search -> fetch -> annotate -> evidence -> rank -> report
protease-pockets "$@" run --stage 1

# Copy the structure approved in config/curation/selection_review.yaml for every protease to data/selected/.
# Fails if a protease has no approved structure or if the approved entry was not eligible in this run.
protease-pockets "$@" validate-selection
