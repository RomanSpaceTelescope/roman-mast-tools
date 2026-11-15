#!/bin/bash
# One-off rerun (2026-11-11, program 1006 only) of roman-phot exposures that did not finish (A, OOM)
# or lost SCAs to the 2026-10-04/05 roman_epsf_lib ModuleNotFoundError (B).
# Plans each program with --reprocess, keeps only the listed exposures, then
# submits A on mem-big-st (360G) and B with the normal 120G settings.
# Notes: notes/rerun_unfinished_2026-11-11.md
#SBATCH --job-name=roman-phot-rerun-plan
#SBATCH --cpus-per-task=2
#SBATCH --partition=mem-med
#SBATCH --mem=8G
#SBATCH --time=04:00:00
set -euo pipefail
source "$HOME/env.sh"
cd "$SLURM_SUBMIT_DIR"
: "${MAST_API_TOKEN:?export MAST_API_TOKEN before sbatch}"
D=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/_runs/rerun_20261111
ROOT=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo
PHOT=(--crowdphot auto --epsf-lib-add "$PWD/s3-nexus/analysis/epsf_lib" --gaia)
mkdir -p "$D/plan" "$D/A/logs" "$D/B/logs"

for P in $(cat "$D"/A_unfinished.txt "$D"/B_modulenotfound.txt | cut -c1-5 | sort -u); do
    echo "[$(date -u +%FT%TZ)] plan program $P"
    roman-phot-batch plan --program "$((10#$P))" --no-dark --reprocess --chunk 1 \
        --manifest "$D/plan/$P.jsonl" --output-root "$ROOT" --runs-root "$D/plan_runs" \
        -- "${PHOT[@]}" | tail -n 1
done

python3 - "$D" <<'EOF'
import json, glob, sys
D = sys.argv[1]
want = {g: set(open(f'{D}/{f}').read().split()) for g, f in
        (('A', 'A_unfinished.txt'), ('B', 'B_modulenotfound.txt'))}
rows = {'A': [], 'B': []}; head = None; redo = []
for m in sorted(glob.glob(f'{D}/plan/*.jsonl')):
    for line in open(m):
        r = json.loads(line)
        if r['type'] == 'header':
            head = head or r; redo.append(r.get('redo_before') or '')
            continue
        for g in rows:
            if r.get('exp_label') in want[g]:
                rows[g].append(r)
for g, rs in rows.items():
    h = dict(head, chunk=1, n_tasks=len(rs), redo_before=max(redo))
    with open(f'{D}/{g}/manifest.jsonl', 'w') as f:
        f.write(json.dumps(h) + '\n')
        for r in rs:
            f.write(json.dumps(r) + '\n')
    found = {r['exp_label'] for r in rs}
    open(f'{D}/{g}/not_planned.txt', 'w').write('\n'.join(sorted(want[g] - found)) + '\n')
    print(g, 'planned', len(rs), 'of', len(want[g]), '; not planned', len(want[g] - found))
EOF

submit() {   # group, extra sbatch args...
    local G=$1; shift
    local N; N=$(($(wc -l < "$D/$G/manifest.jsonl") - 1))
    [[ $N -gt 0 ]] || { echo "$G: nothing to run"; return; }
    local AID; AID=$(sbatch --parsable "$@" --array="0-$((N - 1))%20" \
        --output="$D/$G/logs/%x-%A_%a.out" \
        --export=ALL,MANIFEST="$D/$G/manifest.jsonl",ROMAN_PHOT_ENV="$HOME/env.sh" \
        slurm/phot_array.sbatch)
    local RID; RID=$(sbatch --parsable --dependency="afterany:$AID" \
        --output="$D/$G/logs/%x-%j.out" \
        --export=ALL,MANIFEST="$D/$G/manifest.jsonl",ROMAN_PHOT_ENV="$HOME/env.sh" \
        slurm/phot_report.sbatch)
    echo "$G: $N task(s) -> array $AID, report $RID"
}
submit A --partition=mem-big-st --mem=360G --cpus-per-task=18 --time=08:00:00
submit B --partition="$PARTITION"
