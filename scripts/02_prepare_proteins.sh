#!/usr/bin/env bash
# Step 2 - Prepare every selected structure with the Schrödinger Protein Preparation Workflow.
#
# Input   data/selected/<TARGET>/<PDB>.cif           from step 1
#         config/preparation/default.yaml            the protocol (pH 7.4, OPLS4, ...)
#         config/preparation/targets/<TARGET>.yaml   justified per-protein exceptions (THROMBIN, CHYMOTRYPSIN)
#         config/curation/qc_review.yaml             reviewed QC flags (used by the summary)
# Output  data/prepared/<TARGET>/run1/               prepared complex <TARGET>_<PDB>_prepared_run1.maegz + exports
#         data/prepared/<TARGET>/run2/               identical second run (reproducibility check)
#         reports/protein_preparation/               protocol, validation and QC report per protein + summary
# Needs   Schrödinger (licences: see README); about 1-2 min per run and protein on 4 cores, ~30-60 min in total
#
# Usage   scripts/02_prepare_proteins.sh                      all proteins of config/targets.yaml
#         TARGETS="MASP2 FXA" scripts/02_prepare_proteins.sh  only these
#         scripts/02_prepare_proteins.sh --dry-run            print the Schrödinger commands only
set -euo pipefail
cd "$(dirname "$0")/.."

TARGETS=${TARGETS:-$(python -c 'import yaml; print(" ".join(t["id"] for t in yaml.safe_load(open("config/targets.yaml"))["targets"]))')}

for t in $TARGETS; do
    echo "=== $t"
    protease-pockets "$@" prepare -t "$t" --label run1
    protease-pockets "$@" prepare -t "$t" --label run2
    # 18 pass/fail checks (each run against the deposited structure, run1 against run2) + report-only QC.
    # Stops the script if a check fails.
    protease-pockets "$@" validate-prep -t "$t" --run run1 --run run2
done

protease-pockets "$@" prep-summary
