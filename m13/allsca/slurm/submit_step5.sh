#!/bin/bash
# Step 5 per SCA and kind: search (8 tasks) -> report; var -> ls (4 tasks; reads var_stats.csv).
# usage: submit_step5.sh [--after JOBID] SCA [SCA ...]     (both kinds, ap and dia)
set -euo pipefail
cd "$(dirname "$0")"
DEP=()
if [ "${1:-}" = --after ]; then DEP=(--dependency=afterok:$2); shift 2; fi
for s in "$@"; do
  for k in ap dia; do
    n=s5-$k$s
    j=$(sbatch --parsable "${DEP[@]}" --job-name=$n-search --array=0-7 --export=ALL,M13_SCA=$s,STEP=search,KIND=$k,M13_NTASK=8 step5.sbatch)
    r=$(sbatch --parsable --dependency=afterok:$j --job-name=$n-report --mem=48G --export=ALL,M13_SCA=$s,STEP=report,KIND=$k step5.sbatch)
    v=$(sbatch --parsable "${DEP[@]}" --job-name=$n-var --export=ALL,M13_SCA=$s,STEP=var,KIND=$k step5.sbatch)
    l=$(sbatch --parsable --dependency=afterok:$v --job-name=$n-ls --array=0-3 --export=ALL,M13_SCA=$s,STEP=ls,KIND=$k,LS_NTASK=4 step5.sbatch)
    echo "SCA$s $k: search $j report $r var $v ls $l"
  done
done
