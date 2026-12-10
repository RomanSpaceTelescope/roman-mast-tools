#!/bin/bash
# usage: scripts/l3mosaic/run_l3deep.sh FILTERS(comma) [NTASKS]
# index (login, seconds) -> tile array (cpu-lg, 2 CPU 8G each) -> merge per filter (mem-big-st)
set -e
cd /home/mrizzo/roman-mast-tools
F=$1; N=${2:-50}
L3=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/l3
O=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/l3deep/${F//,/_}
mkdir -p $O/logs
python scripts/l3mosaic/l3_deep.py index $L3 $O --filters $F --bin 2
J=$(sbatch --parsable --array=0-$((N-1)) --partition=cpu-lg --ntasks=1 --cpus-per-task=2 --mem=8G --time=04:00:00 \
    --job-name=l3tile --output=$O/logs/tile_%A_%a.out \
    --wrap "python -W ignore scripts/l3mosaic/l3_deep.py tile $O --task-id \$SLURM_ARRAY_TASK_ID --n-tasks $N")
echo "tile array $J"
for f in ${F//,/ }; do
  M=$(sbatch --parsable --dependency=afterok:$J --partition=mem-big-st --ntasks=1 --cpus-per-task=4 --mem=200G --time=06:00:00 \
      --job-name=l3merge-$f --output=$O/logs/merge_${f}_%j.out \
      --wrap "python -W ignore scripts/l3mosaic/l3_deep.py merge $O --filter $f")
  echo "merge $f $M"
done
