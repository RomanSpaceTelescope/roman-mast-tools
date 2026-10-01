#!/usr/bin/env bash
# Run claude_issue_queue.sh once a night at RUN_AT (default 02:00 America/New_York).
# Start it once per container start, in the background:
#
#   nohup scripts/claude_issue_nightly.sh >/dev/null 2>&1 &
#
# Each night it runs the queue script from origin/master, so merged changes to
# the queue take effect without restarting this loop. A second copy exits at once.
# Logs: $STATE_DIR/nightly.log (plus the queue's own summary.log).
set -uo pipefail

main() {
  local here repo state_dir run_at tz now next
  here=$(cd "$(dirname "$0")" && pwd)
  repo=${REPO_DIR:-$(dirname "$(git -C "$here" rev-parse --path-format=absolute --git-common-dir)")}
  state_dir=${STATE_DIR:-$HOME/.claude/issue-queue/roman-mast-tools}
  run_at=${RUN_AT:-02:00}
  tz=${RUN_TZ:-America/New_York}
  mkdir -p "$state_dir"
  exec 8>"$state_dir/nightly.lock"
  flock -n 8 || { echo "nightly loop already running"; exit 0; }
  exec >>"$state_dir/nightly.log" 2>&1
  echo "$(date -Iseconds) nightly loop started (pid $$, $run_at $tz)"

  while true; do
    now=$(date +%s)
    next=$(TZ=$tz date -d "today $run_at" +%s)
    ((next <= now)) && next=$(TZ=$tz date -d "tomorrow $run_at" +%s)
    # Short naps against the wall clock, so a host sleep doesn't push the run back.
    while (($(date +%s) < next)); do sleep 300; done

    echo "$(date -Iseconds) queue run starting"
    if git -C "$repo" fetch -q origin &&
       git -C "$repo" show origin/master:scripts/claude_issue_queue.sh >"$state_dir/queue.sh"; then
      REPO_DIR=$repo STATE_DIR=$state_dir bash "$state_dir/queue.sh"
      echo "$(date -Iseconds) queue run finished (exit $?)"
    else
      echo "$(date -Iseconds) could not fetch queue script from origin/master; skipped"
    fi
  done
}
main "$@"
