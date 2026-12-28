#!/usr/bin/env bash
set -euo pipefail
project_dir="$(cd "$(dirname "$0")/../.." && pwd)"
build_dir="${TMPDIR:-/tmp}/agave-mp2-unit-${UID}"
mkdir -p "$build_dir"
g++ -std=gnu++11 -Wall -Wextra -pedantic \
  -I"$project_dir/src" \
  "$project_dir/tests/mp2/test_mp2_algebra.cpp" \
  -o "$build_dir/test_mp2_algebra"
"$build_dir/test_mp2_algebra"
python3 "$project_dir/tests/mp2/test_gui_contract.py"
