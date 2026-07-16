#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 1 ]]; then
  echo "Usage: $0 <type/short-description>" >&2
  exit 2
fi

branch="$1"
if [[ ! "$branch" =~ ^(loop|feat|fix|docs|research|data|model|refactor|test|build|ci|chore)/[a-z0-9][a-z0-9._/-]*$ ]]; then
  echo "ERROR: Invalid branch name '$branch'." >&2
  exit 2
fi

if [[ -n "$(git status --porcelain)" ]]; then
  echo "ERROR: Worktree is not clean. Commit or preserve current work first." >&2
  exit 1
fi

git switch main
git switch -c "$branch"
