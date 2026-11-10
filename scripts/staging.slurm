#!/bin/bash
#SBATCH -J qpym2-staging
#SBATCH -A m2812
#SBATCH -q regular
#SBATCH -C cpu
#SBATCH -n 1
#SBATCH -c 1
#SBATCH -t 04:00:00
#SBATCH -o staging_%j.out
#SBATCH -e staging_%j.err

set -euo pipefail

# Run from repository root regardless of submit directory.
REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$REPO_ROOT"

# Activate the project environment (NERSC -> v06).
source activate.sh

ENVIRONMENT="${ENVIRONMENT:-nersc}"
ANALYSIS="${ANALYSIS:-}"
STAGING="${STAGING:-default}"
ROLES="${ROLES:-}"
OVERWRITE="${OVERWRITE:-0}"

CMD=(python -m qpym2.run.run_create_staging -e "$ENVIRONMENT" --staging "$STAGING" --execute)
if [[ -n "$ANALYSIS" ]]; then
  CMD+=(-a "$ANALYSIS")
fi
if [[ -n "$ROLES" ]]; then
  read -r -a role_args <<< "$ROLES"
  CMD+=(--roles "${role_args[@]}")
fi
if [[ "$OVERWRITE" == "1" ]]; then
  CMD+=(--overwrite)
elif [[ "$OVERWRITE" != "0" ]]; then
  echo "OVERWRITE must be 0 or 1 (got: $OVERWRITE)" >&2
  exit 2
fi

echo "[staging] repo: $REPO_ROOT"
echo "[staging] cmd: ${CMD[*]}"
"${CMD[@]}"
