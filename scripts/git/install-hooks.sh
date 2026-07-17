#!/usr/bin/env bash
set -euo pipefail

root="$(git rev-parse --show-toplevel)"
git config --local core.hooksPath .githooks
git config --local commit.template .gitmessage

echo "Installed repository-local hooks from $root/.githooks"
echo "Configured commit template $root/.gitmessage"
