#!/usr/bin/env bash
# Gate runner: incremental batch+GUI build, then every test suite.
set -euo pipefail
export AGAVE_LANG=en   # las pruebas afirman el texto fuente; la GUI normal sale en español
root="$(cd "$(dirname "$0")/.." && pwd)"
for b in batch:agave_batch.pro gui:agave.pro; do
  d="$root/src/build-${b%%:*}"; mkdir -p "$d"
  ( cd "$d" && qmake "../${b#*:}" >/dev/null && make -j"${JOBS:-8}" >/dev/null )
done
bash "$root/tests/propagator/run_propagator_tests.sh"
bash "$root/tests/mp2/run_mp2_unit_tests.sh"
python3 "$root/tests/observatory/test_observatory_contract.py"
bash -c 'd="${TMPDIR:-/tmp}/agave-periodic-$UID"; mkdir -p "$d" && g++ -std=gnu++11 -I"$0/src" "$0/tests/periodic/test_periodic_layout.cpp" -o "$d/t" && "$d/t"' "$root"
python3 "$root/tests/periodic/test_palette_contract.py"
# R0 safety net: JobManager parser (aliases, workflows, static analysis) and constraints.
bin="$root/src/build-batch/agave_batch"
python3 "$root/tests/baseline/test_dump_state.py" "$bin"
python3 "$root/tests/baseline/test_input_roundtrip.py" "$bin"
python3 "$root/tests/baseline/test_parser_aliases.py" "$bin"
python3 "$root/tests/baseline/test_workflows.py" "$bin"
python3 "$root/tests/baseline/test_static_slater.py" "$bin"
python3 "$root/tests/baseline/test_proton_clusters.py" "$bin"
python3 "$root/tests/baseline/test_scf_criteria.py" "$bin"
python3 "$root/tests/baseline/test_opt_criteria.py" "$bin"
python3 "$root/tests/baseline/test_romp2.py" "$bin"
python3 "$root/tests/baseline/test_mermin_roks.py" "$bin"
python3 "$root/tests/baseline/test_adpt_ia.py" "$bin"
python3 "$root/tests/baseline/test_adpt_polar_ff.py" "$bin"
python3 "$root/tests/baseline/test_fukui_condensed.py" "$bin"
python3 "$root/tests/baseline/test_aux_guard.py" "$bin"
python3 "$root/tests/gui/test_gui_driver.py"
bash -c 'd="${TMPDIR:-/tmp}/agave-constraints-$UID"; mkdir -p "$d" && g++ -std=gnu++11 -I"$0/src" "$0/tests/baseline/test_constraints.cpp" -llapacke -llapack -lblas -o "$d/t" && "$d/t"' "$root"
