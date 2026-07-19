#!/usr/bin/env bash
set -euo pipefail

if [[ $# -lt 8 ]]; then
  echo "Usage: $0 '<subject>' '<changes>' '<method>' '<validation>' '<review-agent>' '<reviewed-tree>' '<reviewed-message>' <path>..." >&2
  exit 2
fi

subject="$1"
changes="$2"
method="$3"
validation="$4"
review_agent="$5"
reviewed_tree="$6"
reviewed_message="$7"
shift 7

git add -- "$@"
if git diff --cached --quiet; then
  echo "ERROR: No changes were staged from the supplied paths." >&2
  exit 1
fi

current_tree="$(git write-tree)"
if [[ "$current_tree" != "$reviewed_tree" ]]; then
  echo "ERROR: Staged content does not match the subagent-reviewed tree." >&2
  echo "Reviewed: $reviewed_tree" >&2
  echo "Current:  $current_tree" >&2
  exit 1
fi

current_message="$({ printf '%s\n' "$subject" "Changes: $changes" "Method: $method" "Validation: $validation"; } | sha256sum | awk '{print $1}')"
if [[ "$current_message" != "$reviewed_message" ]]; then
  echo "ERROR: Proposed commit description does not match the subagent-reviewed message." >&2
  echo "Reviewed: $reviewed_message" >&2
  echo "Current:  $current_message" >&2
  exit 1
fi

git commit \
  -m "$subject" \
  -m "Changes: $changes" \
  -m "Method: $method" \
  -m "Validation: $validation" \
  -m "Review-Scope: major" \
  -m "Review-Agent: $review_agent" \
  -m "Review-Verdict: PASS" \
  -m "Reviewed-Tree: $reviewed_tree" \
  -m "Reviewed-Message: $reviewed_message"
