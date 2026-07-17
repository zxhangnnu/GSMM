#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 4 ]]; then
  echo "Usage: $0 '<subject>' '<changes>' '<method>' '<validation>'" >&2
  exit 2
fi

if git diff --cached --quiet; then
  echo "ERROR: No staged changes are available for review." >&2
  exit 1
fi

subject="$1"
changes="$2"
method="$3"
validation="$4"
tree="$(git write-tree)"
message="$({ printf '%s\n' "$subject" "Changes: $changes" "Method: $method" "Validation: $validation"; } | sha256sum | awk '{print $1}')"

printf 'Reviewed-Tree: %s\n' "$tree"
printf 'Reviewed-Message: %s\n' "$message"
printf 'Review-Scope: major\n'
printf 'Subject: %s\n' "$subject"
printf 'Changes: %s\n' "$changes"
printf 'Method: %s\n' "$method"
printf 'Validation: %s\n' "$validation"
printf '\nStaged files:\n'
git diff --cached --name-status
printf '\nStaged diff summary:\n'
git diff --cached --stat
