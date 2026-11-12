#!/bin/bash
#SBATCH --job-name=m13-lc
#SBATCH --partition=cpun-2xlg
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=06:00:00
#SBATCH --array=1,3-18
#SBATCH --output=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/allsca/slurm/lc-%A_%a.out
# Step 4: aperture (lc.py) then DIA (dia_lc.py) light curves; array index = SCA.
set -euo pipefail
source ~/env.sh
A=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/allsca
W=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work
export OMP_NUM_THREADS=8 M13_SCA=${SLURM_ARRAY_TASK_ID}
NN=$(printf %02d "$M13_SCA")
PY=/home/mrizzo/.conda/envs/roman-mast-tools/bin/python
cd "$A"
echo "== lc.py SCA$NN"; $PY lc.py
echo "== dia_lc.py SCA$NN"
M13_DIA=dia M13_LCDIR=$W/sca$NN/dia/lc M13_DITHER=0 M13_ISO=0 $PY dia_lc.py
