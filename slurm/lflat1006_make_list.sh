#!/bin/bash
# Build the visit-id list for slurm/lflat1006_phot.sbatch from MAST (SCA01 L2 rows), for execution plan $1.
# Prints the per-(pass, observation) counts and the array size to use. Run from the repo root after sourcing ~/env.sh + token.
set -euo pipefail
EP=${1:?execution plan}; OUT=slurm/lists/lflat1006_ep${EP}_vids.txt; CSV=$(mktemp)
roman-mast --program 1006 --execution-plan $EP --detector WFI01 --data-level 2 --max-rows 5000 --no-color --quiet --csv $CSV >/dev/null
python -c "
import pandas as pd,sys; d=pd.read_csv('$CSV',dtype={'visit_id':str})
v=sorted(set(d.visit_id.str[:19])); open('$OUT','w').write('\n'.join(v)+'\n')
print(d.groupby(['pass_','observation','optical_element']).size()); print(len(v),'visit ids ->','$OUT')"
