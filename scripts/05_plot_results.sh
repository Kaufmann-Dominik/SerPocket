#!/usr/bin/env bash
# Step 5 - Score the pockets and draw the figures.
#
# Input   data/pockets/MASP2/, data/alignments/, data/prepared/<TARGET>/run1/  from steps 2-4
#         config/score/default.yaml                 defaults and sweep range of the score
#         config/secondary_structure/default.yaml   DSSP settings
# Output  reports/figures/pocket_partners.{png,svg}             table "Pocket residues and their partners"
#         reports/figures/ranking_stability.{png,svg}           "Does the ranking survive the weighting?"
#         reports/figures/secondary_structure_tracks.{png,svg}  DSSP secondary structure, MASP-2 vs each protease
#         reports/figures/*.csv                                 the numbers behind the figures
# Needs   mkdssp (conda env), no Schrödinger, about 1 min
set -euo pipefail
cd "$(dirname "$0")/.."

protease-pockets "$@" secstruct     # DSSP of the ten prepared receptors + secondary_structure_tracks
protease-pockets "$@" score         # pocket similarity score + pocket_partners + ranking_stability
