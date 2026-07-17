#!/usr/bin/env bash
set -euo pipefail

if [[ $# -lt 1 || $# -gt 2 ]]; then
  echo "Usage: $0 <base-sha> [head-sha]" >&2
  exit 2
fi

base="$1"
head="${2:-HEAD}"
zero="0000000000000000000000000000000000000000"
empty_tree="$(git hash-object -t tree /dev/null)"
script_dir="$(cd "$(dirname "$0")" && pwd)"

git rev-parse --verify "${head}^{commit}" >/dev/null
if [[ "$base" == "$zero" ]]; then
  commits="$(git rev-list --reverse "$head")"
  range_label="${zero}..${head}"
else
  git rev-parse --verify "${base}^{commit}" >/dev/null
  if ! git merge-base --is-ancestor "$base" "$head"; then
    echo "ERROR: Base $base is not an ancestor of head $head." >&2
    exit 1
  fi
  commits="$(git rev-list --reverse "${base}..${head}")"
  range_label="${base}..${head}"
fi

if [[ -z "$commits" ]]; then
  echo "ERROR: No commits found in ${range_label}." >&2
  exit 1
fi

while IFS= read -r commit; do
  subject="$(git show -s --format=%s "$commit")"
  body="$(git show -s --format=%B "$commit")"
  if [[ ! "$subject" =~ ^(feat|fix|docs|research|data|model|refactor|test|build|ci|chore|perf|revert)(\([a-z0-9._/-]+\))?!?:\ .{1,72}$ ]]; then
    echo "ERROR: $commit has an invalid Conventional Commit subject: $subject" >&2
    exit 1
  fi
  for field in Changes Method Validation; do
    if ! grep -Eq "^${field}: .+" <<<"$body"; then
      echo "ERROR: $commit is missing '${field}: ...'." >&2
      exit 1
    fi
  done

  parent="$empty_tree"
  if git rev-parse --verify "${commit}^1" >/dev/null 2>&1; then
    parent="$(git rev-parse "${commit}^1")"
  fi

  review_scope="$(sed -n 's/^Review-Scope: //p' <<<"$body" | tail -n 1)"
  if [[ -z "$review_scope" ]]; then
    policy_marker_commit="$(
      git rev-list -n 1 "$commit" -- scripts/git/validate-routine-change.sh
    )"
    if [[ -n "$policy_marker_commit" ]]; then
      echo "ERROR: $commit is missing 'Review-Scope: routine|major' after the review-scope policy became active." >&2
      exit 1
    fi
    review_scope="legacy-major"
  fi

  if [[ "$review_scope" == "routine" ]]; then
    if ! grep -Eq '^Review-Reason: .+' <<<"$body"; then
      echo "ERROR: Routine commit $commit is missing 'Review-Reason: ...'." >&2
      exit 1
    fi
    "$script_dir/validate-routine-change.sh" "$parent" "$commit"
  elif [[ "$review_scope" == "major" || "$review_scope" == "legacy-major" ]]; then
    for field in Review-Agent Review-Verdict Reviewed-Tree Reviewed-Message; do
      if ! grep -Eq "^${field}: .+" <<<"$body"; then
        echo "ERROR: Major commit $commit is missing '${field}: ...'." >&2
        exit 1
      fi
    done
    if ! grep -Eq '^Review-Verdict: PASS$' <<<"$body"; then
      echo "ERROR: Major commit $commit does not have Review-Verdict: PASS." >&2
      exit 1
    fi
    reviewed_tree="$(sed -n 's/^Reviewed-Tree: //p' <<<"$body" | tail -n 1)"
    commit_tree="$(git show -s --format=%T "$commit")"
    if [[ "$reviewed_tree" != "$commit_tree" ]]; then
      echo "ERROR: $commit Reviewed-Tree does not match its commit tree." >&2
      exit 1
    fi
    changes_line="$(grep -m1 '^Changes: ' <<<"$body")"
    method_line="$(grep -m1 '^Method: ' <<<"$body")"
    validation_line="$(grep -m1 '^Validation: ' <<<"$body")"
    expected_message="$({
      printf '%s\n' "$subject" "$changes_line" "$method_line" "$validation_line"
    } | sha256sum | awk '{print $1}')"
    reviewed_message="$(sed -n 's/^Reviewed-Message: //p' <<<"$body" | tail -n 1)"
    if [[ "$reviewed_message" != "$expected_message" ]]; then
      echo "ERROR: $commit Reviewed-Message does not match its description." >&2
      exit 1
    fi
  else
    echo "ERROR: $commit has invalid Review-Scope '$review_scope'." >&2
    exit 1
  fi

  git diff --check "$parent" "$commit"

  max_bytes=$((10 * 1024 * 1024))
  while IFS= read -r -d '' path; do
    if [[ "$path" =~ (^|/)(\.env($|\.)|credentials\.json$)|\.(pem|key)$ ]]; then
      echo "ERROR: $commit adds or modifies likely credential path '$path'." >&2
      exit 1
    fi

    if ! git cat-file -e "${commit}:$path" 2>/dev/null; then
      continue
    fi
    size="$(git cat-file -s "${commit}:$path")"
    if (( size > max_bytes )); then
      echo "ERROR: $commit stores '$path' larger than 10 MiB; use Git LFS." >&2
      exit 1
    fi
    filter="$(git check-attr --source="$commit" filter -- "$path" | sed 's/.*: //')"
    if [[ "$filter" == "lfs" ]]; then
      pointer="$(git show "${commit}:$path")"
      if ! grep -q '^version https://git-lfs.github.com/spec/v1$' <<<"$pointer" ||
         ! grep -Eq '^oid sha256:[0-9a-f]{64}$' <<<"$pointer" ||
         ! grep -Eq '^size [1-9][0-9]*$' <<<"$pointer"; then
        echo "ERROR: $commit marks '$path' for LFS but does not store a valid pointer." >&2
        exit 1
      fi
    fi
  done < <(git diff --name-only --diff-filter=ACMR -z "$parent" "$commit")
done <<<"$commits"

echo "Review-scope history and repository hygiene PASS: ${range_label}"
