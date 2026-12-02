#!/bin/bash
#SBATCH --job-name=lolo34-stacks
#SBATCH --partition=mem-sm
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=01:00:00
#SBATCH --output=slurm/_runs/sbatch/lolo34-stacks-%A_%a.out
source ~/env.sh
conda activate roman-mast-tools 2>/dev/null || source activate roman-mast-tools
cd /home/mrizzo/roman-mast-tools
/usr/bin/time -v python scripts/lolo34/stacks.py --inventory ${INVENTORY:-s3-nexus/01024/lolo34/lolo_files.csv} \
    --out ${STACK_OUT:-s3-nexus/01024/lolo34/stacks} ${RUN_DIR:+--run-dir $RUN_DIR} --task ${SLURM_ARRAY_TASK_ID} 2>&1 | grep -v "^\s*\(Page\|File\|Socket\|Signal\|Swap\|Volun\|Invol\|Average\|Major\|Minor\|Exit\|Percent\|System\|User\)"
