#!/bin/bash
# SLURM array task: QA one filter of the deep1deg2 satjump mosaics (index 0..4 over filter_* dirs)
cd /home/mrizzo/roman-mast-tools
N=s3-nexus/01084/mosaics_deep1deg2_satjump_20261211; O=s3-nexus/01084/mosaics_selfcal_noclean_20261209
L=($(ls -d $N/filter_*/ | xargs -n1 basename)); l=${L[$SLURM_ARRAY_TASK_ID]}
python -u scripts/deep1084/qa_filter.py $N/$l $N/qa $O/$l
