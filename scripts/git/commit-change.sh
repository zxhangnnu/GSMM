#!/usr/bin/env bash
set -euo pipefail

if [[ $# -lt 5 ]]; then
  echo "Usage: $0 '<type>(<scope>): <summary>' '<changes>' '<method>' '<validation>' <path>..." >&2
  exit 2
fi

subject="$1"
changes="$2"
method="$3"
validation="$4"
shift 4

git add -- "$@"
if git diff --cached --quiet; then
  echo "ERROR: No changes were staged from the supplied paths." >&2
  exit 1
fi

git commit \
  -m "$subject" \
  -m "Changes: $changes" \
  -m "Method: $method" \
  -m "Validation: $validation"
