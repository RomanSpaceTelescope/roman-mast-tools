#!/bin/bash
# Step 3/4: CrowdPhot own-ePSF on the skip-2 L2 (SCA01 F106). IMG=data|dumo. Array 1-93: 1-49 tight, 50-93 wide.
# Same roman-phot options as slurm/crowd_epsf_movie_1006.sbatch, but --l2-dir instead of MAST.
#SBATCH --job-name=skip2-phot
#SBATCH --partition=cpun-2xlg
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=06:00:00
#SBATCH --array=1-93%12
#SBATCH --output=slurm/_runs/sbatch/skip2_phot_%A_%a.out
set -euo pipefail
source ~/env.sh
cd /home/mrizzo/roman-mast-tools
export MAST_API_TOKEN="${MAST_API_TOKEN:-$(cat mast_api_token.txt)}"
X=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/experiments/crowd_epsf_skip2
T=$SLURM_ARRAY_TASK_ID
if [ $T -le 49 ]; then P=0100601001001003; N=$T; else P=0100601002001003; N=$((T-49)); fi
VID=$P$(printf %03d $N)
ROOT=$X/$IMG
mkdir -p "$ROOT"
printf '[paths]\noutput_root = %s\n' "$ROOT" > "$ROOT/config.ini"
roman-phot --config "$ROOT/config.ini" --l2-dir $X/l2root/01006/l2 --visit-id "$VID" --exposures 1 --scas 1 \
  --crowdphot on --crowdphot-image "$IMG" --crowdphot-epsf-stars 3000 --crowdphot-epsf-min-snr 50 --crowdphot-epsf-cycles 2 --crowdphot-refit-epsf
