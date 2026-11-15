#!/bin/bash
# L-flats for program 1006 from slurm/lflat1006_phot.sbatch outputs: one task per (image, filter);
# each fits tight, wide and both grids, all SCAs, --flux corrected (defaults: degree 4, pam on).
# Array index 1-16: 1-8 = data F213..F087, 9-16 = dumo.
#SBATCH --job-name=lf1006-fit
#SBATCH --partition=mem-big-st
#SBATCH --array=1-16%5
#SBATCH --cpus-per-task=16
#SBATCH --mem=360G
#SBATCH --time=24:00:00
#SBATCH --output=slurm/_runs/sbatch/lf1006_fit_%A_%a.out
set -uo pipefail
source ~/env.sh
cd /home/mrizzo/roman-mast-tools
EP=${EP:-1}; SUF=$([ "$EP" = 1 ] || echo _ep$EP)
N=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/experiments/lflat_1006_cp59$SUF
FILTS=(f213 f062 f106 f129 f158 f184 f146 f087)
i=$((SLURM_ARRAY_TASK_ID-1)); IMG=$([ $i -lt 8 ] && echo data || echo dumo); F=${FILTS[$((i%8))]}
E2=$(printf %02d $EP); T=01006${E2}001; W=01006${E2}002   # pass 1 = tight, pass 2 = wide; filter from the folder suffix
mkdir -p $N/lists
for SET in tight wide both; do
  case $SET in tight) PF="$T";; wide) PF="$W";; both) PF="$T $W";; esac
  L=$N/lists/${IMG}_${F}_${SET}.txt; : > $L
  for p in $PF; do ls -d $N/$IMG/01006/exposures/${p}*_${F} >> $L 2>/dev/null; done
  echo "=== lflat $IMG $F $SET: $(wc -l < $L) exposures"
  roman-lflat fit $(cat $L) --filters ${F^^} --flux corrected \
    --title "1006 ${F^^} all SCAs CrowdPhot.jl #59 ($IMG, $SET grid)" --out-dir $N/lflat/${IMG}_${F}_${SET}
done
