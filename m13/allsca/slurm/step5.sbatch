#!/bin/bash
#SBATCH --job-name=m13-s5
#SBATCH --partition=cpun-2xlg
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=06:00:00
#SBATCH --output=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/allsca/slurm/s5-%x-%A_%a.out
# Step 5 for one SCA: sbatch --export=ALL,M13_SCA=N,STEP=search|report|var|ls,KIND=ap|dia [--array=0-7]
# search / ls split stars over the array (M13_NTASK / LS_NTASK must match the --array size). See submit_step5.sh.
set -euo pipefail
source ~/env.sh
A=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/allsca
NN=$(printf %02d "$M13_SCA")
S=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/sca$NN
PY=/home/mrizzo/.conda/envs/roman-mast-tools/bin/python
export OMP_NUM_THREADS=2
if [ "$KIND" = dia ]; then
  export M13_LCDIR=$S/dia/lc M13_DITHER=0 M13_ISO=0; LCD=$S/dia/lc; OD=$S/dia/var
else
  LCD=$S/phot/lc_r2.5; OD=$S/var
fi
mkdir -p "$OD"
cd "$A"
case "$STEP" in
  search) M13_NTASK=${M13_NTASK:-8} $PY search.py search ;;
  report) $PY search.py report ;;
  var)    cd "$OD" && $PY "$A/var.py" "$S" "$LCD" "$OD" ;;
  ls)     $PY ls.py "$S" "${LS_NTASK:-4}" "$LCD" "$OD" ;;
  *) echo "unknown STEP $STEP"; exit 1 ;;
esac
