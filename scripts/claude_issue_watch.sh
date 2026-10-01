#!/usr/bin/env bash
# Show what the queue's Claude session for an issue is doing, from its
# transcript: one line per tool call or message.
#
#   scripts/claude_issue_watch.sh 28        # last 40 steps
#   scripts/claude_issue_watch.sh 28 -f     # follow live
#
# To open the session itself (read-only look, or to take over after the queue
# is done with it): cd .claude/worktrees/issue-<N> && claude --resume
set -euo pipefail
n=${1:?usage: $0 ISSUE [-f]}
repo=$(dirname "$(git -C "$(dirname "$0")" rev-parse --path-format=absolute --git-common-dir)")
dir=~/.claude/projects/$(echo "$repo/.claude/worktrees/issue-$n" | sed 's#[^A-Za-z0-9]#-#g')
f=$(ls -t "$dir"/*.jsonl 2>/dev/null | head -1) || true
[[ -n $f ]] || { echo "no transcript yet for issue $n ($dir)"; exit 1; }
echo "# $f"

fmt='select(.type=="assistant") | .timestamp[11:19] as $t | .message.content[]? |
  if .type=="tool_use" then
    "\($t)  \(.name): \(.input.description // .input.command // .input.file_path // .input.pattern // .input.prompt // "" | tostring | gsub("\n";" ") | .[:150])"
  elif .type=="text" then "\($t)  > \(.text | gsub("\n";" ") | .[:200])"
  else empty end'

if [[ ${2:-} == -f ]]; then
  tail -n 40 -f "$f" | jq --unbuffered -r "$fmt"
else
  jq -r "$fmt" "$f" | tail -n 40
fi
