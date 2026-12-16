#!/bin/bash
# SLURM array: plan skycells for filter index $SLURM_ARRAY_TASK_ID over the deep 60'x60' box
cd /home/mrizzo/roman-mast-tools
C=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084
M=${M:-$C/mosaics_deep1deg2_satjump_20261211}; W=${W:-$C/rc_deep1deg2}; BOX=${BOX:-"264.15836 73.12373 60 60"}
L=(filter_F087_n12 filter_F106_n24 filter_F129_n48 filter_F158_n213 filter_F184_n108); l=${L[$SLURM_ARRAY_TASK_ID]}; f=$(echo $l | cut -d_ -f2)
python -u scripts/rc1084deep/plan_cells.py $M/$l/mosaic_inputs.csv /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/l2 $f $BOX $W/plan_$f.json --block 3 --workers 16
