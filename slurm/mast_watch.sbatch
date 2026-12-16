#!/bin/bash
# roman-mast-watch as a SLURM chain: one poll, then queue the next one for the
# next 11:00 or 23:00 UTC (override with HOURS_UTC="05 17"). Start it once, from
# the repo root (anonymous MAST access: no token needed):
#   sbatch slurm/mast_watch.sbatch
# Stop it:      scancel --name=mast-watch
# See it:       squeue -u $USER -n mast-watch   (NODELIST(REASON) shows the start time with -o "%i %S")
# Output:       $OUT (default <repo>/mast-watch); logs in _runs/mastwatch-<jobid>.out
# Extra roman-mast-watch options go after the script name: sbatch slurm/mast_watch.sbatch --days 3
# Memory: peak was 2.5 GB for a 2-day poll (job 94900); 12 GB leaves room.
#SBATCH --job-name=mast-watch
#SBATCH --partition=cpun-2xlg
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=02:00:00
#SBATCH --output=_runs/mastwatch-%j.out
set -o pipefail
source ~/env.sh
REPO="${SLURM_SUBMIT_DIR:?}"; cd "$REPO" || exit 1
OUT="${OUT:-$REPO/mast-watch}"
HOURS_UTC="${HOURS_UTC:-11 23}"

# Next slot strictly after now, in UTC; --begin takes the cluster's local time.
now=$(date -u +%s); next=""
for day in 0 1; do
  for h in $HOURS_UTC; do
    t=$(date -u -d "$(date -u -d "+$day day" +%F) $h:00:00" +%s)
    if [ "$t" -gt "$now" ] && { [ -z "$next" ] || [ "$t" -lt "$next" ]; }; then next=$t; fi
  done
done
# Queue the next poll first, so a failed poll doesn't end the chain; skip if
# one is already pending (watcher started twice).
if [ -z "$(squeue -h -u "$USER" -n mast-watch -t PENDING -o %i)" ]; then
  sbatch --begin="$(date -d @"$next" +%Y-%m-%dT%H:%M:%S)" "$REPO/slurm/mast_watch.sbatch" "$@"
else
  echo "mast_watch.sbatch: a later poll is already pending; not queueing another"
fi

# --days 3 covers a missed slot or two; the state file keeps polls incremental.
roman-mast-watch --out "$OUT" --once --quiet --days 3 "$@"
