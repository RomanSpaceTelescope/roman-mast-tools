#!/bin/bash
# SLURM array: one block of skycells per task. Usage: sbatch --array=... block_array.sh F158 filter_F158_n213
# (same settings as the F158 block-11 pilot, job 90441)
source ~/env.sh
export MAST_API_TOKEN="$(cat /home/mrizzo/roman-mast-tools/mast_api_token.txt)"
cd /home/mrizzo/roman-mast-tools
F=$1; L=$2
C=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084; W=${W:-$C/rc_deep1deg2}; M=${M:-$C/mosaics_deep1deg2_satjump_20261211}   # override for other runs
PAT=$M/patterns/$L   # F087 has no patterns dir: run_block.py then subtracts nothing
python -u scripts/rc1084deep/run_block.py $W/plan_$F.json $SLURM_ARRAY_TASK_ID $M/$L/mosaic_inputs.csv $PAT $W/$F --par 3 --workers 24 --scratch /scratch
