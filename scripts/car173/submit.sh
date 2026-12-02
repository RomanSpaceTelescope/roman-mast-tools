#!/bin/bash
# CAR-173 pass 4 (program 1025 darks): L1 -> L2 with the installed romancal
# (1.2.0, latest on PyPI), only the SCA files in CAR173_pass04_missing_wcs.csv.
# Runs from the repo root: bash scripts/car173/submit.sh
set -euo pipefail
cd /home/mrizzo/roman-mast-tools
source ~/env.sh
export MAST_API_TOKEN="$(cat mast_api_token.txt)"
RUN=$ROMAN_PHOT_OUTPUT_ROOT/_runs/car173-pass04
mkdir -p $RUN/logs
# 1. plan every pass-4 DARK L1 file (--include-mast-l2: MAST has an L2 but it lacks the WCS)
roman-l1-batch plan --manifest $RUN/full.jsonl --program 1025 --pass 4 --filter DARK --include-mast-l2 >/dev/null
# 2. restrict to the CSV, 2 files per task (599 tasks < MaxArraySize)
N=$(python scripts/car173/filter_manifest.py $RUN/full.jsonl CAR173_pass04_missing_wcs.csv $RUN/manifest.jsonl 2)
# 3. array (download ramp + ExposurePipeline) then report
A=$(sbatch --parsable --partition=mem-med --cpus-per-task=2 --mem=32G --time=02:00:00 --array=0-$((N-1))%18 --output=$RUN/logs/%x-%A_%a.out \
  --export=ALL,MANIFEST=$RUN/manifest.jsonl,ROMAN_PHOT_ENV=$HOME/env.sh slurm/l1_array.sbatch)
R=$(sbatch --parsable --partition=mem-med --dependency=afterany:$A --output=$RUN/logs/%x-%j.out \
  --export=ALL,MANIFEST=$RUN/manifest.jsonl,ROMAN_PHOT_ENV=$HOME/env.sh slurm/l1_report.sbatch)
echo "array $A report $R run dir $RUN"
