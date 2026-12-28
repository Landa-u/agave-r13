#!/usr/bin/env bash
set -euo pipefail

script_dir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
root_dir=$(CDPATH= cd -- "$script_dir/../../.." && pwd)
data_dir="$script_dir/data"
binary=${1:-"$root_dir/src/build-batch/agave_batch"}
result_dir=${AGAVE_MP2_TEST_DIR:-$(mktemp -d "${TMPDIR:-/tmp}/agave_mp2_integration.XXXXXX")}

if [[ ! -x "$binary" ]]; then
  echo "ERROR: batch executable is not available: $binary" >&2
  exit 2
fi
binary=$(readlink -f "$binary")
mkdir -p "$result_dir"/{legacy,baseline_ref,r1,u1,r2,frozen,low_memory,invalid_auto,invalid_r,restart,restart_v8}

run_case() {
  local threads=$1 case_dir=$2 input=$3
  cp "$data_dir/BASIS" "$data_dir/H2.xyz" "$data_dir/$input" "$case_dir/"
  (
    cd "$case_dir"
    AGAVE_BASIS="$case_dir/BASIS" OMP_NUM_THREADS="$threads" \
      "$binary" "$case_dir/$input" >stdout.log 2>stderr.log
  )
}

"$root_dir/tests/mp2/run_mp2_unit_tests.sh" >"$result_dir/unit_tests.log"
run_case 1 "$result_dir/legacy" h2_baseline.inp
if [[ -n "${AGAVE_BASELINE_EXECUTABLE:-}" ]]; then
  baseline_binary=$(readlink -f "$AGAVE_BASELINE_EXECUTABLE")
  if [[ ! -x "$baseline_binary" ]]; then
    echo "ERROR: AGAVE_BASELINE_EXECUTABLE is not executable: $baseline_binary" >&2
    exit 2
  fi
  cp "$data_dir/BASIS" "$data_dir/H2.xyz" "$data_dir/h2_baseline.inp" "$result_dir/baseline_ref/"
  (
    cd "$result_dir/baseline_ref"
    AGAVE_BASIS="$result_dir/baseline_ref/BASIS" OMP_NUM_THREADS=1 \
      "$baseline_binary" "$result_dir/baseline_ref/h2_baseline.inp" >stdout.log 2>stderr.log
  )
fi
run_case 1 "$result_dir/r1" h2_r_mp2.inp
run_case 1 "$result_dir/u1" h2_u_mp2.inp
run_case 2 "$result_dir/r2" h2_r_mp2.inp
run_case 1 "$result_dir/frozen" h2_r_mp2_frozen.inp
run_case 1 "$result_dir/low_memory" h2_low_memory.inp
! run_case 1 "$result_dir/invalid_auto" h2_invalid_auto_mp2.inp || { echo "ERROR: rc 0 on invalid input" >&2; exit 1; }
! run_case 1 "$result_dir/invalid_r" h2_invalid_r_open_shell.inp || { echo "ERROR: rc 0 on invalid input" >&2; exit 1; }

grep -q 'CONVERGED AND CERTIFIED' "$result_dir/legacy/h2_baseline.out"
grep -q 'MP2 ON requires an explicit REFERENCE R or REFERENCE U' "$result_dir/invalid_auto/stderr.log"
grep -q 'Restricted reference requested for species ELECTRON with Nalpha=2 and Nbeta=0' \
  "$result_dir/invalid_r/stdout.log"
grep -q 'MP2 block requires .* above limit 1 MiB' \
  "$result_dir/low_memory/h2_low_memory_mp2_report.txt"
grep -q 'FINAL STATUS: PARTIAL_NUMERIC_FAILURE' \
  "$result_dir/low_memory/h2_low_memory_mp2_report.txt"

cp "$data_dir/h2_restart.inp" "$result_dir/restart/"
cp "$result_dir/r1/h2_r_mp2.agvchk" "$result_dir/restart/"
(
  cd "$result_dir/restart"
  AGAVE_BASIS="$result_dir/r1/BASIS" OMP_NUM_THREADS=1 \
    "$binary" "$result_dir/restart/h2_restart.inp" >stdout.log 2>stderr.log
)

if [[ -n "${AGAVE_BASELINE_EXECUTABLE:-}" ]]; then
  cp "$data_dir/BASIS" "$data_dir/h2_restart_v8.inp" "$result_dir/restart_v8/"
  cp "$result_dir/baseline_ref/h2_baseline.agvchk" "$result_dir/restart_v8/"
  (
    cd "$result_dir/restart_v8"
    AGAVE_BASIS="$result_dir/restart_v8/BASIS" OMP_NUM_THREADS=1 \
      "$binary" "$result_dir/restart_v8/h2_restart_v8.inp" >stdout.log 2>stderr.log
  )
  grep -q '^AGAVE_VISUAL_CHECKPOINT 9$' "$result_dir/restart_v8/h2_restart_v8.agvchk"
fi

python3 - "$result_dir" <<'PY'
import csv
import math
import pathlib
import sys

root = pathlib.Path(sys.argv[1])

def total(path):
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    row = next(row for row in rows if row["sector"] == "TOTAL")
    return {key: row[key] for key in row}

r1 = total(root / "r1/h2_r_mp2_mp2_summary.csv")
u1 = total(root / "u1/h2_u_mp2_mp2_summary.csv")
r2 = total(root / "r2/h2_r_mp2_mp2_summary.csv")
restart = total(root / "restart/h2_restart_mp2_summary.csv")
frozen = total(root / "frozen/h2_r_mp2_frozen_mp2_summary.csv")
expected = {
    "hf_energy_hartree": -0.53616275506245969,
    "total_correlation_hartree": -0.023214012304559738,
    "mp2_energy_hartree": -0.55937676736701947,
}

for key in ("hf_energy_hartree", "total_correlation_hartree", "mp2_energy_hartree"):
    values = [float(row[key]) for row in (r1, u1, r2, restart)]
    if not all(math.isfinite(value) for value in values):
        raise SystemExit(f"non-finite {key}: {values}")
    if max(values) - min(values) > 1.0e-13:
        raise SystemExit(f"R/U/thread/restart mismatch for {key}: {values}")
    if abs(float(frozen[key]) - values[0]) > 1.0e-13:
        raise SystemExit(f"zero-core H2 frozen policy changed {key}")
    if abs(values[0] - expected[key]) > 1.0e-13:
        raise SystemExit(f"H2 regression mismatch for {key}: {values[0]} != {expected[key]}")

if r1["route"] != "RMP2" or u1["route"] != "UMP2":
    raise SystemExit("explicit RMP2/UMP2 routes were not preserved")
if restart["reference_requested"] != "R" or restart["route"] != "RMP2":
    raise SystemExit("checkpoint did not preserve the MP2 reference/configuration")
if frozen["core_policy"] != "FROZEN_CORE":
    raise SystemExit("explicit frozen-core policy was not preserved")
if any(row["status"] != "PARTIAL_STABILITY_NOT_AVAILABLE" for row in (r1, u1, r2, restart)):
    raise SystemExit("unexpected certification status")

with (root / "r1/h2_r_mp2_hf_spin_diagnostics.csv").open(newline="") as stream:
    spin = next(csv.DictReader(stream))
if abs(float(spin["s2_hf"])) > 1.0e-12:
    raise SystemExit(f"closed-shell <S^2> is not zero: {spin['s2_hf']}")

with (root / "r1/h2_r_mp2_hf_final_contacts.csv").open(newline="") as stream:
    contacts = list(csv.DictReader(stream))
contact = next(row for row in contacts if row["contact"] == "E_ALPHA_E_BETA")
if contact["status"] != "TESTED" or float(contact["error_bohr_minus_3"]) > 1.0e-6:
    raise SystemExit(f"contact quadrature check failed: {contact}")
same_spin = [row for row in contacts if row["contact"] in {"E_ALPHA_ALPHA", "E_BETA_BETA"}]
if len(same_spin) != 2 or any(row["definition"] != "HF_SAME_SPIN_PAIR_CONTACT" or
                              row["status"] != "TESTED" or
                              abs(float(row["value_bohr_minus_3"])) > 1.0e-10
                              for row in same_spin):
    raise SystemExit(f"same-spin HF pair contact did not cancel: {same_spin}")

checkpoint_config = next(line for line in (root / "r1/h2_r_mp2.agvchk").read_text().splitlines()
                         if line.startswith("MP2_CONFIG ")).split()
if len(checkpoint_config) != 17:
    raise SystemExit(f"unexpected MP2_CONFIG v9 field count: {len(checkpoint_config)}")
restart_report = (root / "restart/h2_restart_mp2_report.txt").read_text()
audit_line = next(line for line in restart_report.splitlines()
                  if line.startswith("Sector/counting/spin/contact tolerances:"))
audit_values = [float(value.strip()) for value in audit_line.split(":", 1)[1].split("/")]
if any(abs(value - expected) > abs(expected) * 1.0e-14
       for value, expected in zip(audit_values, (1.0e-11, 2.0e-12, 3.0e-6, 4.0e-6))):
    raise SystemExit("checkpoint did not round-trip custom MP2 audit tolerances")

print("H2 HF legacy route: PASS")
print("RMP2/UMP2 closed-shell equivalence: PASS")
print("1-thread/2-thread energy reproducibility: PASS")
print("v9 checkpoint MP2 configuration round-trip: PASS")
if (root / "restart_v8/h2_restart_v8.agvchk").exists():
    print("historical v8 checkpoint load and v9 rewrite: PASS")
print("all-electron/frozen-core policy selection: PASS")
print("invalid AUTO/R reference guards: PASS")
print("MP2 workspace memory guard: PASS")
print("HF <S^2>, opposite-spin product contact, and same-spin pair cancellation: PASS")
print(f"HF={r1['hf_energy_hartree']} Ecorr={r1['total_correlation_hartree']} EMP2={r1['mp2_energy_hartree']}")
print("Certification remains PARTIAL_STABILITY_NOT_AVAILABLE by design.")
PY

if [[ -n "${AGAVE_BASELINE_EXECUTABLE:-}" ]]; then
  python3 - "$result_dir" <<'PY'
import csv
import pathlib
import sys

root = pathlib.Path(sys.argv[1])

def rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))

old = rows(root / "baseline_ref/h2_baseline_cycles.csv")
new = rows(root / "legacy/h2_baseline_cycles.csv")
if len(old) != len(new):
    raise SystemExit(f"baseline cycle count changed: {len(old)} != {len(new)}")
for before, after in zip(old, new):
    for field in ("cycle", "diis_used", "diis_event", "certification_mode", "certified", "converged", "failed"):
        if before[field] != after[field]:
            raise SystemExit(f"baseline iterative decision changed in {field}: {before[field]} != {after[field]}")
    for field in ("total_energy", "delta_energy", "active_mixing"):
        if abs(float(before[field]) - float(after[field])) > 1.0e-13:
            raise SystemExit(f"baseline numeric field changed in {field}: {before[field]} != {after[field]}")

old_routes = rows(root / "baseline_ref/h2_baseline_spin_routes.csv")
new_routes = rows(root / "legacy/h2_baseline_spin_routes.csv")
if old_routes != new_routes:
    raise SystemExit("baseline spin route changed")
if (root / "baseline_ref/h2_baseline_energy_components.csv").read_bytes() != \
   (root / "legacy/h2_baseline_energy_components.csv").read_bytes():
    raise SystemExit("baseline energy decomposition changed")

def normalized_checkpoint(path):
    lines = path.read_text().splitlines()
    return [line for line in lines[1:] if not line.startswith((
        "REFERENCE_MODE ", "MP2_CONFIG ", "TIMING_CSV "))]

if normalized_checkpoint(root / "baseline_ref/h2_baseline.agvchk") != \
   normalized_checkpoint(root / "legacy/h2_baseline.agvchk"):
    raise SystemExit("baseline SCF checkpoint payload changed")
print("pristine baseline vs MP2-OFF energy/cycles/DIIS/route/decomposition/checkpoint payload: PASS")
PY
else
  echo "Pristine baseline executable comparison: SKIP (set AGAVE_BASELINE_EXECUTABLE)"
fi

echo "Integration results: $result_dir"
