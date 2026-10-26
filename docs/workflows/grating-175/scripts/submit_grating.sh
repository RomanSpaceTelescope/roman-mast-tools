#!/bin/bash
# usage: submit_grating.sh NAME WORKDIR OUTDIR <roman-psf-grating selection+extraction args>
# count -> array (one task per SCA file, 40 at once) -> merge (afterany)
set -euo pipefail
NAME=$1 W=$2 O=$3; shift 3
source ~/env.sh; export ROMAN_PHOT_ENV=~/env.sh
export MAST_API_TOKEN=$(cat /home/mrizzo/roman-mast-tools/mast_api_token.txt)
cd /home/mrizzo/roman-mast-tools        # tasks find mast_api_token.txt here
mkdir -p "$W/logs" "$O"
ARGS=("$@" --work-dir "$W" --out-dir "$O")
N=$(roman-psf-grating "${ARGS[@]}" --count 2>/dev/null | tail -1 | grep -oE '[0-9]+' | head -1)
echo "$NAME: $N files"
DEP=afterany
for ((OFF=0; OFF<N; OFF+=1000)); do
  L=$(( N-OFF < 1000 ? N-OFF : 1000 ))
  J=$(sbatch --parsable -p $PARTITION --job-name=gr-$NAME --cpus-per-task=2 --mem=8G --time=01:00:00 \
       --array=0-$((L-1))%40 -o "$W/logs/%A_%a.out" /home/mrizzo/roman-mast-tools/docs/workflows/grating-175/scripts/grating_chunk.sbatch $OFF "${ARGS[@]}")
  DEP=$DEP:$J; echo "array $J: files $OFF-$((OFF+L-1))"
done
M=$(sbatch --parsable --job-name=grm-$NAME --cpus-per-task=2 --mem=${MERGE_MEM:-24G} --time=08:00:00 \
     --dependency=$DEP -o "$W/logs/merge_%j.out" slurm/run_tool.sbatch roman-psf-grating "${ARGS[@]}" --merge)
echo "merge $M"
