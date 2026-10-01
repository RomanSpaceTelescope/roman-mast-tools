#!/usr/bin/env bash
# Work roman-mast-tools issues one at a time, each in a fresh headless Claude
# Code session running the mast-tools-issue skill
# (.claude/skills/mast-tools-issue/SKILL.md).
#
# Queue = open issues labeled $LABEL, oldest first, where the label was added
# by the person running this ($APPROVER). An issue leaves the queue once
# branch issue-<N> exists on origin (i.e. the routine pushed it), or after
# $MAX_ATTEMPTS failed tries.
#
#   scripts/claude_issue_queue.sh            # work the queue
#   scripts/claude_issue_queue.sh --dry-run  # show what would run
#   scripts/claude_issue_queue.sh 31 34      # work these issues (no label check)
#
# Reports land in $STATE_DIR: summary.log (one line per issue per run) and
# issue-<N>.<timestamp>.log (Claude's final message / errors).
set -uo pipefail

# Main checkout, even when this script runs from a worktree.
REPO_DIR=${REPO_DIR:-$(dirname "$(git -C "$(dirname "$0")" rev-parse --path-format=absolute --git-common-dir)")}
LABEL=${LABEL:-claude}
APPROVER=${APPROVER:-$(gh api user -q .login)}
TIME_LIMIT=${TIME_LIMIT:-3h}          # per issue
MAX_ISSUES=${MAX_ISSUES:-5}           # per run
MAX_ATTEMPTS=${MAX_ATTEMPTS:-2}
STATE_DIR=${STATE_DIR:-$HOME/.claude/issue-queue/roman-mast-tools}
SETTINGS=${SETTINGS:-$REPO_DIR/.claude/settings.local.json}
SKILL_FILE=${SKILL_FILE:-$(cd "$(dirname "$0")/.." && pwd)/.claude/skills/mast-tools-issue/SKILL.md}

dry_run=0
explicit=()
for a in "$@"; do
  case $a in
    --dry-run) dry_run=1 ;;
    [0-9]*) explicit+=("$a") ;;
    *) echo "usage: $0 [--dry-run] [ISSUE ...]" >&2; exit 2 ;;
  esac
done

mkdir -p "$STATE_DIR"
exec 9>"$STATE_DIR/lock"
flock -n 9 || { echo "another queue run is active; exiting"; exit 0; }

cd "$REPO_DIR" || exit 1
git fetch -q origin || { echo "git fetch failed" >&2; exit 1; }
GH_REPO=$(gh repo view --json nameWithOwner -q .nameWithOwner) || exit 1
export GH_REPO

note() { printf '%s\t%s\t%s\n' "$(date -Iseconds)" "$1" "$2" | tee -a "$STATE_DIR/summary.log"; }

# Who added the label most recently.
labeler() {
  gh api --paginate "repos/$GH_REPO/issues/$1/events" \
    -q ".[] | select(.event==\"labeled\" and .label.name==\"$LABEL\") | .actor.login" | tail -n 1
}

if ((${#explicit[@]})); then
  queue=("${explicit[@]}")
else
  mapfile -t queue < <(gh issue list --label "$LABEL" --state open --limit 200 \
    --json number,createdAt -q 'sort_by(.createdAt)[] | .number')
fi

ran=0
for n in "${queue[@]}"; do
  ((ran >= MAX_ISSUES)) && { note "#$n" "deferred (MAX_ISSUES=$MAX_ISSUES reached)"; continue; }

  if ! ((${#explicit[@]})); then
    who=$(labeler "$n")
    [[ $who == "$APPROVER" ]] || { note "#$n" "skipped: label added by ${who:-unknown}, not $APPROVER"; continue; }
  fi
  if git ls-remote --exit-code --heads origin "issue-$n" >/dev/null 2>&1; then
    pr=$(gh pr list --head "issue-$n" --state all --json url -q '.[0].url')
    ((${#explicit[@]})) && note "#$n" "skipped: issue-$n already on origin ${pr:-(no PR)}"
    continue
  fi
  attempts_file="$STATE_DIR/issue-$n.attempts"
  attempts=$(cat "$attempts_file" 2>/dev/null || echo 0)
  if ((attempts >= MAX_ATTEMPTS)) && ! ((${#explicit[@]})); then
    note "#$n" "skipped: $attempts failed attempts (run it by number to retry)"
    continue
  fi

  if ((dry_run)); then
    note "#$n" "would run (attempt $((attempts + 1)))"
    continue
  fi

  wt="$REPO_DIR/.claude/worktrees/issue-$n"
  if [[ ! -d $wt ]]; then
    if git show-ref -q --verify "refs/heads/issue-$n"; then
      git worktree add -q "$wt" "issue-$n"
    else
      git worktree add -q -b "issue-$n" "$wt" origin/master
    fi || { note "#$n" "FAILED: could not create worktree"; continue; }
  fi

  echo $((attempts + 1)) >"$attempts_file"
  log="$STATE_DIR/issue-$n.$(date +%Y%m%dT%H%M%S).log"
  settings_args=()
  [[ -f $SETTINGS ]] && settings_args=(--settings "$SETTINGS")
  model_args=()
  [[ -n ${CLAUDE_MODEL:-} ]] && model_args=(--model "$CLAUDE_MODEL")
  # Normally the skill comes with master; before that (testing a change to
  # it), point the session at this script's copy instead.
  prompt="/mast-tools-issue $n"
  if [[ ! -f $wt/.claude/skills/mast-tools-issue/SKILL.md ]]; then
    prompt="Read $SKILL_FILE and follow it for issue #$n."
  fi

  (cd "$wt" && timeout --kill-after=60 "$TIME_LIMIT" \
    claude -p "$prompt" --permission-mode bypassPermissions \
      "${settings_args[@]}" "${model_args[@]}") >"$log" 2>&1 </dev/null
  rc=$?
  ran=$((ran + 1))

  pr=$(gh pr list --head "issue-$n" --state all --json url,isDraft \
    -q '.[0] | if . then .url + (if .isDraft then " (draft)" else "" end) else "" end')
  if [[ -n $pr ]]; then
    rm -f "$attempts_file"
    note "#$n" "PR $pr"
  elif ((rc == 124)); then
    note "#$n" "TIMEOUT after $TIME_LIMIT, no PR; see $log"
  else
    note "#$n" "no PR (exit $rc); see $log"
  fi
done
((${#queue[@]})) || note "-" "queue empty"
