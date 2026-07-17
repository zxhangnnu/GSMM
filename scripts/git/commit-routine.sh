#!/usr/bin/env bash
set -euo pipefail

if [[ $# -lt 6 ]]; then
  echo "Usage: $0 '<subject>' '<changes>' '<method>' '<validation>' '<routine-reason>' <path>..." >&2
  exit 2
fi

subject="$1"
changes="$2"
method="$3"
validation="$4"
routine_reason="$5"
shift 5

if [[ -z "$routine_reason" ]]; then
  echo "ERROR: Routine commits require a non-empty Review-Reason." >&2
  exit 2
fi

git add -- "$@"
if git diff --cached --quiet; then
  echo "ERROR: No changes were staged from the supplied paths." >&2
  exit 1
fi

"$(dirname "$0")/validate-routine-change.sh" --cached

git commit \
  -m "$subject" \
  -m "Changes: $changes" \
  -m "Method: $method" \
  -m "Validation: $validation" \
  -m "Review-Scope: routine" \
  -m "Review-Reason: $routine_reason"
