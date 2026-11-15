#!/bin/bash
# Test of roman-l1-batch --skip-resultants 2: ONE program-1006 F106 WFI01 ramp (visit 0100601001001003001), first 2 resultants dropped.
# Compare with the full-ramp smoke test in experiments/romancal_120_smoke (same ramp, same --skip).
# Usage: source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"; sbatch slurm/romancal_skip2_test.sbatch
#SBATCH --job-name=romancal-skip2
#SBATCH --partition=cpun-2xlg
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=02:00:00
#SBATCH --output=slurm/_runs/sbatch/romancal_skip2_%j.out
set -euo pipefail
source ~/env.sh
cd /home/mrizzo/roman-mast-tools
export MAST_API_TOKEN="${MAST_API_TOKEN:-$(cat mast_api_token.txt)}"
OUT=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/experiments/romancal_skip2b_test
mkdir -p $OUT
roman-l1-batch plan --manifest $OUT/manifest.jsonl --program 1006 --visit-id 0100601001001003001 --filter F106 --scas 1 \
  --include-mast-l2 --limit 1 --output-root $OUT --force --skip source_catalog,tweakreg --skip-resultants 2
roman-l1-batch run --manifest $OUT/manifest.jsonl --index 0
roman-l1-batch report --manifest $OUT/manifest.jsonl
