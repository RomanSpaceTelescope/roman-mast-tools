#!/bin/bash
# Smoke test of romancal 1.2.0: calibrate ONE program-1006 F106 WFI01 L1 ramp (plan --limit 1 --include-mast-l2, then run).
# Usage: source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"; sbatch slurm/romancal_120_smoke.sbatch
#SBATCH --job-name=romancal120
#SBATCH --partition=cpun-2xlg
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=02:00:00
#SBATCH --output=slurm/_runs/sbatch/romancal120_%j.out
set -euo pipefail
source ~/env.sh
cd /home/mrizzo/roman-mast-tools
export MAST_API_TOKEN="${MAST_API_TOKEN:-$(cat mast_api_token.txt)}"
OUT=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/experiments/romancal_120_smoke
mkdir -p $OUT
roman-l1-batch plan --manifest $OUT/manifest.jsonl --program 1006 --visit-id 0100601001001003001 --filter F106 --scas 1 \
  --include-mast-l2 --limit 1 --output-root $OUT --force --skip source_catalog,tweakreg
roman-l1-batch run --manifest $OUT/manifest.jsonl --index 0
roman-l1-batch report --manifest $OUT/manifest.jsonl
cat $OUT/*/l1_summary.csv 2>/dev/null || find $OUT -name l1_summary.csv -exec cat {} \;
