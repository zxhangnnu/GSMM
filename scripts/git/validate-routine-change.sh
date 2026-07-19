#!/usr/bin/env bash
set -euo pipefail

if [[ $# -eq 1 && "$1" == "--cached" ]]; then
  diff_args=(--cached)
  range_label="staged change"
  source_kind="index"
elif [[ $# -eq 2 ]]; then
  base="$1"
  head="$2"
  git rev-parse --verify "${base}^{commit}" >/dev/null
  git rev-parse --verify "${head}^{commit}" >/dev/null
  diff_args=("$base" "$head")
  range_label="${base}..${head}"
  source_kind="commit"
else
  echo "Usage: $0 --cached | <parent-commit> <commit>" >&2
  exit 2
fi

max_files=8
max_changed_lines=120
changed_files=0

while IFS= read -r -d '' status && IFS= read -r -d '' path; do
  changed_files=$((changed_files + 1))
  if [[ "$status" != "A" && "$status" != "M" ]]; then
    echo "ERROR: Routine changes cannot delete, rename, copy, or change file type: $status $path" >&2
    exit 1
  fi

  case "$path" in
    AGENTS.md|CONTRIBUTING.md|.gitmessage|docs/governance/*|docs/protocols/*|docs/decisions/*|docs/reviews/*)
      echo "ERROR: Routine changes cannot modify policy, protocol, decision, or review path '$path'." >&2
      exit 1
      ;;
    README.md|CHANGELOG.md|reports/figures/README.md|reports/tables/README.md)
      ;;
    *)
      echo "ERROR: Routine changes are limited to approved Markdown documentation paths; '$path' requires Review-Scope: major." >&2
      exit 1
      ;;
  esac

  if [[ "$source_kind" == "index" ]]; then
    read -r mode blob stage _ < <(git ls-files --stage -- "$path")
    if [[ "$stage" != "0" ]]; then
      echo "ERROR: Routine changes require a resolved stage-0 file: $path" >&2
      exit 1
    fi
  else
    read -r mode object_type blob _ < <(git ls-tree "$head" -- "$path")
    if [[ "$object_type" != "blob" ]]; then
      echo "ERROR: Routine changes require a regular blob: $path" >&2
      exit 1
    fi
  fi
  if [[ "$mode" != "100644" ]]; then
    echo "ERROR: Routine changes require a non-executable regular file (mode 100644): $path has mode $mode" >&2
    exit 1
  fi

  pointer_first_line="$(git cat-file blob "$blob" | sed -n '1p')"
  if [[ "$pointer_first_line" == "version https://git-lfs.github.com/spec/v1" ]]; then
    echo "ERROR: Routine changes cannot contain a Git LFS pointer: $path" >&2
    exit 1
  fi
done < <(git diff "${diff_args[@]}" --name-status --diff-filter=ACDMRTUXB -z)

if (( changed_files == 0 )); then
  echo "ERROR: No changes found for routine-scope validation." >&2
  exit 1
fi
if (( changed_files > max_files )); then
  echo "ERROR: Routine change touches $changed_files files; limit is $max_files." >&2
  exit 1
fi

changed_lines=0
while IFS=$'\t' read -r added deleted path; do
  if [[ "$added" == "-" || "$deleted" == "-" ]]; then
    echo "ERROR: Routine changes cannot contain binary or Git LFS content: $path" >&2
    exit 1
  fi
  changed_lines=$((changed_lines + added + deleted))
done < <(git diff "${diff_args[@]}" --numstat)

if (( changed_lines > max_changed_lines )); then
  echo "ERROR: Routine change modifies $changed_lines lines; limit is $max_changed_lines." >&2
  exit 1
fi

git diff "${diff_args[@]}" --check
echo "Routine change scope PASS: ${range_label}; files=${changed_files}; changed_lines=${changed_lines}"
