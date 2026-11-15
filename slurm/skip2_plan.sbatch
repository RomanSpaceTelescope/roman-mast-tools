#!/bin/bash
# Step 1/4 of the first-2-resultants-dropped rerun (1006 F106 SCA01, tight + wide close dithers): roman-l1-batch plans.
# Driver: slurm/skip2_submit.sh. Plans: tight 0100601001001003* (49 visits), wide 0100601002001003* (44).
#SBATCH --job-name=skip2-plan
#SBATCH --partition=cpun-2xlg
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=slurm/_runs/sbatch/skip2_plan_%j.out
set -euo pipefail
source ~/env.sh
cd /home/mrizzo/roman-mast-tools
export MAST_API_TOKEN="${MAST_API_TOKEN:-$(cat mast_api_token.txt)}"
X=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/experiments/crowd_epsf_skip2
mkdir -p $X
for P in 0100601001001003 0100601002001003; do
  roman-l1-batch plan --manifest $X/manifest_$P.jsonl --program 1006 --visit-id "$P*" --filter F106 --scas 1 \
    --include-mast-l2 --output-root $X/l2root --skip source_catalog,tweakreg --skip-resultants 2
done
