#!/usr/bin/env bash
# Work roman-mast-tools issues one at a time, each in a fresh headless Claude
# Code session running the mast-tools-issue skill
# (.claude/skills/mast-tools-issue/SKILL.md).
#
# Approval: the issue is assigned to the person running the queue
# ($APPROVER), or that person added the `claude` label.
# Labels carry the state, on GitHub, so every machine and person sees it:
#   claude          approved (needed only to retry, or for issues not assigned to you)
#   claude-working  claimed by a queue run (set before any work starts)
#   claude-done     PR opened
#   claude-failed   no PR; add `claude` to approve another try
#   claude-skip     never pick this up from the queue (e.g. you're working it yourself)
# An issue is worked at most once per approval. It is also skipped while it is
# assigned to anyone besides $APPROVER, has an open PR that closes or refs it
# (Closes/Fixes/Resolves/Refs #N), or already has an issue-<N> branch on origin.
#
#   scripts/claude_issue_queue.sh            # work the queue
#   scripts/claude_issue_queue.sh --dry-run  # show what would run
#   scripts/claude_issue_queue.sh 31 34      # work these issues now (no approval needed)
#
# The list is re-read after every issue, so issues approved mid-run are picked
# up in the same run (up to $MAX_ISSUES). Reports land in $STATE_DIR:
# summary.log (one line per issue) and issue-<N>.<timestamp>.log (the
# session's final message / errors).
set -uo pipefail

# Main checkout, even when this script runs from a worktree.
REPO_DIR=${REPO_DIR:-$(dirname "$(git -C "$(dirname "$0")" rev-parse --path-format=absolute --git-common-dir)")}
LABEL=${LABEL:-claude}
APPROVER=${APPROVER:-$(gh api user -q .login)}
TIME_LIMIT=${TIME_LIMIT:-3h}          # per issue
MAX_ISSUES=${MAX_ISSUES:-10}          # per run
CLAUDE_MODEL=${CLAUDE_MODEL:-opus}
CLAUDE_BIN=${CLAUDE_BIN:-claude}       # e.g. CLAUDE_BIN=true to test the label flow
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
if ! ((dry_run)); then
  exec 9>"$STATE_DIR/lock"
  flock -n 9 || { echo "another queue run is active; exiting"; exit 0; }
fi

cd "$REPO_DIR" || exit 1
git fetch -q origin || { echo "git fetch failed" >&2; exit 1; }
GH_REPO=$(gh repo view --json nameWithOwner -q .nameWithOwner) || exit 1
export GH_REPO
for l in "$LABEL-working:fbca04:Claude issue routine is working this" \
         "$LABEL-done:0e8a16:Claude issue routine opened a PR" \
         "$LABEL-failed:d93f0b:Claude issue routine got no PR; re-add $LABEL to retry" \
         "$LABEL-skip:cccccc:Claude issue routine must not pick this up"; do
  IFS=: read -r name color desc <<<"$l"
  gh label create "$name" --color "$color" --description "$desc" >/dev/null 2>&1 || true
done

note() {
  local line; line=$(printf '%s\t%s\t%s' "$(date -Iseconds)" "$1" "$2")
  echo "$line"; ((dry_run)) || echo "$line" >>"$STATE_DIR/summary.log"
}

# Who added the label most recently.
labeler() {
  gh api --paginate "repos/$GH_REPO/issues/$1/events" \
    -q ".[] | select(.event==\"labeled\" and .label.name==\"$LABEL\") | .actor.login" | tail -n 1
}

# Why issue $1 must not be worked now (empty = OK). Needs a fresh view: $2 = 1
# in queue mode, where it needs an approval (assigned to us, or our label).
blocker() {
  local n=$1 need_approval=$2 info state is_pr labels assignees
  info=$(gh api "repos/$GH_REPO/issues/$n" \
    -q '"\(.state)|\(has("pull_request"))|\([.labels[].name]|join(","))|\([.assignees[].login]|join(","))"') || { echo "cannot read issue"; return; }
  IFS='|' read -r state is_pr labels assignees <<<"$info"   # not tab: empty fields would collapse
  [[ $is_pr == false ]] || { echo "#$n is a pull request, not an issue"; return; }
  [[ $state == open ]] || { echo "issue is $state"; return; }
  [[ ,$labels, == *,$LABEL-working,* ]] && { echo "already claimed ($LABEL-working)"; return; }
  if ((need_approval)); then
    [[ ,$labels, == *,$LABEL-skip,* ]] && { echo "opted out ($LABEL-skip)"; return; }
    if [[ ,$labels, == *,$LABEL,* ]]; then
      local who; who=$(labeler "$n")
      [[ $who == "$APPROVER" || ,$assignees, == *,$APPROVER,* ]] ||
        { echo "label added by ${who:-unknown}, not $APPROVER"; return; }
    else
      [[ ,$labels, == *,$LABEL-done,* ]] && { echo "already done ($LABEL-done)"; return; }
      [[ ,$labels, == *,$LABEL-failed,* ]] && { echo "failed before; add $LABEL to retry"; return; }
      [[ ,$assignees, == *,$APPROVER,* ]] || { echo "not assigned to $APPROVER or labeled $LABEL"; return; }
    fi
  fi
  for a in ${assignees//,/ }; do
    [[ $a == "$APPROVER" ]] || { echo "assigned to $a"; return; }
  done
  if git ls-remote --exit-code --heads origin "issue-$n" >/dev/null 2>&1; then
    echo "issue-$n already on origin $(gh pr list --head "issue-$n" --state all --json url -q '.[0].url')"; return
  fi
  local pr
  pr=$(gh pr list --state open --limit 200 --json url,body,closingIssuesReferences \
    -q "[.[] | select(([.closingIssuesReferences[].number] | index($n)) or (.body | test(\"(?i)\\\\b(close[sd]?|fix(e[sd])?|resolve[sd]?|refs?)[: ]+#$n\\\\b\")))][0].url // empty")
  [[ -n $pr ]] && { echo "open PR closes/refs it: $pr"; return; }
}

# Next issue to work, oldest first, into $NEXT (empty = none). Notes each
# skip once per run. Not called in $(...): it must update `seen`.
declare -A seen=()
next_issue() {
  NEXT=""
  local list n why
  if ((${#explicit[@]})); then
    list="${explicit[*]}"
  else
    # Labeled `claude`, plus assigned to us and not already handled.
    list=$( { gh issue list --label "$LABEL" --state open --limit 200 --json number,createdAt
              gh issue list --assignee "$APPROVER" --state open --limit 200 --json number,createdAt \
                --search "-label:$LABEL-done -label:$LABEL-failed -label:$LABEL-working -label:$LABEL-skip"
            } | jq -rs 'add | unique_by(.number) | sort_by(.createdAt)[] | .number' | tr '\n' ' ')
  fi
  for n in $list; do
    [[ -n ${seen[$n]:-} ]] && continue
    seen[$n]=1
    why=$(blocker "$n" $((${#explicit[@]} == 0)))
    if [[ -n $why ]]; then note "#$n" "skipped: $why"; continue; fi
    NEXT=$n; return
  done
}

ran=0
while ((ran < MAX_ISSUES)); do
  next_issue
  n=$NEXT
  [[ -n $n ]] || break
  if ((dry_run)); then note "#$n" "would run"; continue; fi

  # Claim first, so no other queue (or person looking at the issue) starts it.
  gh issue edit "$n" --add-label "$LABEL-working" --remove-label "$LABEL,$LABEL-failed" >/dev/null ||
    { note "#$n" "FAILED: could not claim (label edit)"; continue; }

  wt="$REPO_DIR/.claude/worktrees/issue-$n"
  if [[ ! -d $wt ]]; then
    if git show-ref -q --verify "refs/heads/issue-$n"; then
      git worktree add -q "$wt" "issue-$n"
    else
      git worktree add -q -b "issue-$n" "$wt" origin/master
    fi || { note "#$n" "FAILED: could not create worktree"
            gh issue edit "$n" --add-label "$LABEL-failed" --remove-label "$LABEL-working" >/dev/null; continue; }
  fi

  log="$STATE_DIR/issue-$n.$(date +%Y%m%dT%H%M%S).log"
  settings_args=()
  [[ -f $SETTINGS ]] && settings_args=(--settings "$SETTINGS")
  # Normally the skill comes with master; before that (testing a change to
  # it), point the session at this script's copy instead.
  prompt="/mast-tools-issue $n"
  if [[ ! -f $wt/.claude/skills/mast-tools-issue/SKILL.md ]]; then
    prompt="Read $SKILL_FILE and follow it for issue #$n."
  fi

  # --strict-mcp-config with no --mcp-config: no MCP servers / connectors.
  (cd "$wt" && timeout --kill-after=60 "$TIME_LIMIT" \
    "$CLAUDE_BIN" -p "$prompt" --model "$CLAUDE_MODEL" --permission-mode bypassPermissions \
      --strict-mcp-config "${settings_args[@]}") >"$log" 2>&1 </dev/null
  rc=$?
  ran=$((ran + 1))

  pr=$(gh pr list --head "issue-$n" --state all --json url,isDraft \
    -q '.[0] | if . then .url + (if .isDraft then " (draft)" else "" end) else "" end')
  if [[ -n $pr ]]; then
    gh issue edit "$n" --add-label "$LABEL-done" --remove-label "$LABEL-working" >/dev/null
    note "#$n" "PR $pr"
  else
    gh issue edit "$n" --add-label "$LABEL-failed" --remove-label "$LABEL-working" >/dev/null
    unpushed=$(git -C "$wt" rev-list --count origin/master..HEAD 2>/dev/null || echo 0)
    why="exit $rc"; ((rc == 124)) && why="TIMEOUT after $TIME_LIMIT"
    note "#$n" "no PR ($why, $unpushed local commit(s) not pushed in $wt); see $log"
  fi
done
((ran >= MAX_ISSUES)) && note "-" "stopped at MAX_ISSUES=$MAX_ISSUES; the rest wait for the next run"
((ran || dry_run)) || note "-" "nothing to run"
