#!/usr/bin/env bash
# Run claude_issue_queue.sh at fixed times of day: RUN_AT (default
# "02:00 12:00 17:00") in RUN_TZ (default America/New_York).
# Start it once per container start, in the background:
#
#   setsid nohup scripts/claude_issue_schedule.sh >/dev/null 2>&1 &
#
# Each run uses the queue script from origin/master, so merged changes to the
# queue take effect without restarting this loop. A second copy exits at once.
# Runs never overlap: the loop waits for each run to end, and slots that pass
# meanwhile are skipped (the queue keeps working new issues within a run).
# Logs: $STATE_DIR/schedule.log (plus the queue's own summary.log).
set -uo pipefail

# Earliest of the RUN_AT times that is still ahead of now (epoch seconds).
next_run() {
  local tz=$1 now=$2 best="" t s
  shift 2
  for day in today tomorrow; do
    for t in "$@"; do
      s=$(TZ=$tz date -d "$day $t" +%s)
      ((s > now)) && { [[ -z $best ]] || ((s < best)); } && best=$s
    done
    [[ -n $best ]] && break
  done
  echo "$best"
}

main() {
  local here repo state_dir tz next
  local -a times
  here=$(cd "$(dirname "$0")" && pwd)
  repo=${REPO_DIR:-$(dirname "$(git -C "$here" rev-parse --path-format=absolute --git-common-dir)")}
  state_dir=${STATE_DIR:-$HOME/.claude/issue-queue/roman-mast-tools}
  read -ra times <<<"${RUN_AT:-02:00 12:00 17:00}"
  tz=${RUN_TZ:-America/New_York}
  mkdir -p "$state_dir"
  exec 8>"$state_dir/schedule.lock"
  flock -n 8 || { echo "schedule loop already running"; exit 0; }
  exec >>"$state_dir/schedule.log" 2>&1
  echo "$(date -Iseconds) schedule loop started (pid $$, ${times[*]} $tz)"

  while true; do
    next=$(next_run "$tz" "$(date +%s)" "${times[@]}")
    echo "$(date -Iseconds) next run $(TZ=$tz date -d "@$next" '+%F %H:%M %Z')"
    # Short naps against the wall clock, so a host sleep doesn't push the run back.
    while (($(date +%s) < next)); do sleep 300; done

    echo "$(date -Iseconds) queue run starting"
    if git -C "$repo" fetch -q origin &&
       git -C "$repo" show origin/master:scripts/claude_issue_queue.sh >"$state_dir/queue.sh.new" &&
       mv "$state_dir/queue.sh.new" "$state_dir/queue.sh"; then
      REPO_DIR=$repo STATE_DIR=$state_dir bash "$state_dir/queue.sh"
      echo "$(date -Iseconds) queue run finished (exit $?)"
    else
      echo "$(date -Iseconds) could not fetch queue script from origin/master; skipped"
    fi
  done
}
main "$@"
