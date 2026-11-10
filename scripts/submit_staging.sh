#!/bin/bash
# Simple helper to submit staging to NERSC.
#
# Usage:
#   bash scripts/submit_staging.sh
#   ENVIRONMENT=nersc ANALYSIS=base bash scripts/submit_staging.sh
#   ROLES="bkg_mc data" OVERWRITE=1 bash scripts/submit_staging.sh
#   bash scripts/submit_staging.sh -- --time=01:00:00
set -euo pipefail

cd "$(dirname "$0")/.."

SBATCH_EXTRA=()
if [[ "${1:-}" == "--" ]]; then
  shift
  SBATCH_EXTRA=("$@")
fi

if [[ ${#SBATCH_EXTRA[@]} -gt 0 ]]; then
  sbatch "${SBATCH_EXTRA[@]}" scripts/staging.slurm
else
  sbatch scripts/staging.slurm
fi
