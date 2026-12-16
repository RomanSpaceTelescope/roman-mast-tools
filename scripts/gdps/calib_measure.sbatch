#!/bin/bash
#SBATCH --job-name=gdps-cal
#SBATCH --array=0-4
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=_runs/gdps_cal_%A_%a.out
# One array task per exposure: calib_measure.py on its 18 SCA grism L2s.
source ~/env.sh; export PATH=/home/mrizzo/.conda/envs/roman-mast-tools/bin:$PATH
B=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01091; O=$B/analysis/gdps_calib
EXPS=(0109101001001001001_0001 0109101001001001001_0012 0109101001001001001_0024 0109101002001001001_0001 0109101003001001001_0001)
E=${EXPS[$SLURM_ARRAY_TASK_ID]}; mkdir -p $O/meas
for f in $B/l2/r${E}_wfi*_grism_cal.asdf; do s=$(basename $f _cal.asdf)
  python -I scripts/gdps/calib_measure.py $f $O/gaia/${E}_gaia.ecsv $O/meas/${s}.csv 17.5 2>&1 | grep -v -i warn; done
