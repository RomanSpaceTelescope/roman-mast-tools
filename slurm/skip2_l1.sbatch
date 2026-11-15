#!/bin/bash
# Step 2/4: L1 -> L2 with the first 2 resultants dropped. Array 0-92: 0-48 tight manifest, 49-92 wide manifest.
#SBATCH --job-name=skip2-l1
#SBATCH --partition=cpun-2xlg
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=02:00:00
#SBATCH --array=0-92%20
#SBATCH --output=slurm/_runs/sbatch/skip2_l1_%A_%a.out
set -euo pipefail
source ~/env.sh
cd /home/mrizzo/roman-mast-tools
export MAST_API_TOKEN="${MAST_API_TOKEN:-$(cat mast_api_token.txt)}"
X=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/experiments/crowd_epsf_skip2
T=$SLURM_ARRAY_TASK_ID
if [ $T -lt 49 ]; then P=0100601001001003; I=$T; else P=0100601002001003; I=$((T-49)); fi
roman-l1-batch run --manifest $X/manifest_$P.jsonl --index $I
