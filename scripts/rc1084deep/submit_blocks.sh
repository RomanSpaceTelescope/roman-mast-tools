#!/bin/bash
# After plan_array.sh: submit one block_array.sh array per filter, sized from plan_<F>.json. Needs M, W exported.
cd /home/mrizzo/roman-mast-tools; source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
declare -A T=([F158]=12:00:00 [F184]=8:00:00 [F129]=4:00:00 [F106]=3:00:00 [F087]=3:00:00)
declare -A P=([F158]=4 [F184]=3 [F129]=2 [F106]=2 [F087]=2)
for l in filter_F158_n213 filter_F184_n108 filter_F129_n48 filter_F106_n24 filter_F087_n12; do
  f=$(echo $l | cut -d_ -f2); n=$(python -c "import json;print(len(json.load(open('$W/plan_$f.json'))['blocks']))")
  mkdir -p $W/$f $W/logs
  sbatch --partition=mem-big-st --exclusive --ntasks=1 --cpus-per-task=48 --mem=0 --time=${T[$f]} \
    --array=0-$((n-1))%${P[$f]} --job-name=rc-$f --output=$W/logs/%x-%A_%a.out \
    --export=ALL,M=$M,W=$W scripts/rc1084deep/block_array.sh $f $l
  echo "$f: $n blocks"
done
