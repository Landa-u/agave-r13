#!/usr/bin/env bash
set -euo pipefail

script_dir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
root_dir=$(CDPATH= cd -- "$script_dir/../../.." && pwd)
data_dir="$script_dir/data"
binary=${1:-"$root_dir/src/build-batch/agave_batch"}
result_dir=${AGAVE_MP2_MC_TEST_DIR:-$(mktemp -d "${TMPDIR:-/tmp}/agave_mp2_mc.XXXXXX")}

if [[ ! -x "$binary" ]]; then
  echo "ERROR: batch executable is not available: $binary" >&2
  exit 2
fi
binary=$(readlink -f "$binary")
mkdir -p "$result_dir"/{proton_r,proton_u,proton_frozen,frozen_ambiguous,hydrogen_pb4,hydrogen_pb5,baseline_new_proton,baseline_old_proton,baseline_new_hydrogen,baseline_old_hydrogen}

run_proton() {
  local input=$1 case_dir=$2
  cp "$data_dir/BASIS" "$data_dir/oxygen.xyz" "$data_dir/$input" "$case_dir/"
  (
    cd "$case_dir"
    AGAVE_BASIS="$case_dir/BASIS" OMP_NUM_THREADS=1 \
      "$binary" "$case_dir/$input" >stdout.log 2>stderr.log
  )
}

run_proton proton_r_1a1b_mp2.inp "$result_dir/proton_r"
run_proton proton_u_2a0b_mp2.inp "$result_dir/proton_u"
run_proton proton_r_frozen_mp2.inp "$result_dir/proton_frozen"
run_proton oxygen_frozen_ambiguous.inp "$result_dir/frozen_ambiguous"
grep -q 'tabulated core exceeds doubly occupied electronic orbitals' \
  "$result_dir/frozen_ambiguous/oxygen_frozen_ambiguous_mp2_report.txt"

python3 - "$result_dir" <<'PY'
import csv
import math
import pathlib
import sys

root = pathlib.Path(sys.argv[1])

def rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))

def audit(case, base, route):
    summary = rows(root / case / f"{base}_mp2_summary.csv")
    sectors = {row["sector"]: row for row in summary}
    if set(sectors) != {"ee", "pp", "ep", "TOTAL"}:
        raise SystemExit(f"{case}: missing sector: {set(sectors)}")
    summed = sum(float(sectors[key]["energy_hartree"]) for key in ("ee", "pp", "ep"))
    total = float(sectors["TOTAL"]["energy_hartree"])
    if abs(summed - total) > 1.0e-12:
        raise SystemExit(f"{case}: sector sum mismatch")
    if sectors["TOTAL"]["route"] != route:
        raise SystemExit(f"{case}: route mismatch")
    if not all(float(sectors[key]["energy_hartree"]) <= 0.0 for key in ("ee", "pp", "ep")):
        raise SystemExit(f"{case}: unexpected sector sign")
    return sectors

r = audit("proton_r", "proton_r_1a1b_mp2", "RMP2")
u = audit("proton_u", "proton_u_2a0b_mp2", "UMP2")
frozen = audit("proton_frozen", "proton_r_frozen_mp2", "RMP2")
if r["pp"]["model"] != "PROTON_FERMIONIC" or r["ep"]["model"] != "ELECTRON_PROTON_DISTINGUISHABLE":
    raise SystemExit("global PROTON model labels are wrong")
if frozen["TOTAL"]["core_policy"] != "FROZEN_CORE":
    raise SystemExit("global PROTON frozen-core policy is missing")
if abs(float(frozen["pp"]["energy_hartree"]) - float(r["pp"]["energy_hartree"])) > 1.0e-13:
    raise SystemExit("electronic frozen core changed the all-active proton-proton sector")
if abs(float(frozen["ee"]["energy_hartree"]) - float(r["ee"]["energy_hartree"])) < 1.0e-10:
    raise SystemExit("electronic frozen core did not change the electronic sector")
frozen_report = (root / "proton_frozen/proton_r_frozen_mp2_mp2_report.txt").read_text()
if "Frozen electronic spatial orbitals: 1" not in frozen_report or "index=0" not in frozen_report:
    raise SystemExit("frozen electronic orbital index/energy audit is incomplete")

spin = rows(root / "proton_u/proton_u_2a0b_mp2_hf_spin_diagnostics.csv")
proton_spin = next(row for row in spin if row["species"].startswith("PROTON"))
if abs(float(proton_spin["s2_hf"]) - 2.0) > 1.0e-12:
    raise SystemExit(f"2alpha/0beta proton <S^2> mismatch: {proton_spin}")

contacts = rows(root / "proton_r/proton_r_1a1b_mp2_hf_final_contacts.csv")
opposite = [row for row in contacts if row["contact"] in {"E_ALPHA_E_BETA", "P_ALPHA_P_BETA"}]
if {row["contact"] for row in opposite} != {"E_ALPHA_E_BETA", "P_ALPHA_P_BETA"}:
    raise SystemExit("electronic/protonic contact rows are incomplete")
if any(row["definition"] != "HF_FINAL_PRODUCT_CONTACT" or row["status"] != "TESTED" for row in opposite):
    raise SystemExit("global PROTON final contact diagnostic failed")
same_spin = [row for row in contacts if row["definition"] == "HF_SAME_SPIN_PAIR_CONTACT"]
if len(same_spin) != 4 or any(row["status"] != "TESTED" or
                              abs(float(row["value_bohr_minus_3"])) > 1.0e-10
                              for row in same_spin):
    raise SystemExit(f"global PROTON same-spin pair contact did not cancel: {same_spin}")

print("global PROTON ee/pp/ep sector decomposition: PASS")
print("global PROTON RMP2/UMP2 dispatch: PASS")
print("global PROTON 2alpha/0beta <S^2>=2: PASS")
print("global PROTON opposite-spin contacts and same-spin pair cancellation: PASS")
print("electronic frozen core with all-active proton sector: PASS")
print("ambiguous frozen-core selection rejection: PASS")
PY

compare_scf_baseline() {
  local new_dir=$1 old_dir=$2 base=$3 label=$4
  python3 - "$new_dir" "$old_dir" "$base" "$label" <<'PY'
import csv
import pathlib
import sys

new_dir, old_dir, base, label = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2]), sys.argv[3], sys.argv[4]

def rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))

before = rows(old_dir / f"{base}_cycles.csv")
after = rows(new_dir / f"{base}_cycles.csv")
if len(before) != len(after):
    raise SystemExit(f"{label}: baseline cycle count changed: {len(before)} != {len(after)}")
for old, new in zip(before, after):
    for field in ("cycle", "diis_used", "diis_event", "certification_mode", "certified", "converged", "failed"):
        if old[field] != new[field]:
            raise SystemExit(f"{label}: iterative decision changed in {field}: {old[field]} != {new[field]}")
    for field in ("total_energy", "delta_energy", "active_mixing"):
        if abs(float(old[field]) - float(new[field])) > 1.0e-13:
            raise SystemExit(f"{label}: numeric field changed in {field}: {old[field]} != {new[field]}")
if rows(old_dir / f"{base}_spin_routes.csv") != rows(new_dir / f"{base}_spin_routes.csv"):
    raise SystemExit(f"{label}: spin route changed")
if (old_dir / f"{base}_energy_components.csv").read_bytes() != (new_dir / f"{base}_energy_components.csv").read_bytes():
    raise SystemExit(f"{label}: energy decomposition changed")

def normalized_checkpoint(path):
    lines = path.read_text().splitlines()
    return [line for line in lines[1:] if not line.startswith((
        "REFERENCE_MODE ", "MP2_CONFIG ", "TIMING_CSV "))]

if normalized_checkpoint(old_dir / f"{base}.agvchk") != normalized_checkpoint(new_dir / f"{base}.agvchk"):
    raise SystemExit(f"{label}: SCF checkpoint payload changed")
print(f"pristine baseline vs MP2-OFF {label} energy/cycles/DIIS/route/decomposition/checkpoint payload: PASS")
PY
}

if [[ -n "${AGAVE_BASELINE_EXECUTABLE:-}" ]]; then
  baseline_binary=$(readlink -f "$AGAVE_BASELINE_EXECUTABLE")
  if [[ ! -x "$baseline_binary" ]]; then
    echo "ERROR: AGAVE_BASELINE_EXECUTABLE is not executable: $baseline_binary" >&2
    exit 2
  fi
  for case_dir in "$result_dir/baseline_new_proton" "$result_dir/baseline_old_proton"; do
    cp "$data_dir/BASIS" "$data_dir/oxygen.xyz" "$data_dir/proton_baseline.inp" "$case_dir/"
  done
  (
    cd "$result_dir/baseline_new_proton"
    AGAVE_BASIS="$result_dir/baseline_new_proton/BASIS" OMP_NUM_THREADS=1 \
      "$binary" "$result_dir/baseline_new_proton/proton_baseline.inp" >stdout.log 2>stderr.log
  )
  (
    cd "$result_dir/baseline_old_proton"
    AGAVE_BASIS="$result_dir/baseline_old_proton/BASIS" OMP_NUM_THREADS=1 \
      "$baseline_binary" "$result_dir/baseline_old_proton/proton_baseline.inp" >stdout.log 2>stderr.log
  )
  compare_scf_baseline "$result_dir/baseline_new_proton" "$result_dir/baseline_old_proton" proton_baseline PROTON
else
  echo "Pristine PROTON baseline comparison: SKIP (set AGAVE_BASELINE_EXECUTABLE)"
fi

if [[ -n "${AGAVE_NUCLEAR_BASIS:-}" && -f "${AGAVE_NUCLEAR_BASIS}" ]]; then
  for specification in \
    "hydrogen_pb4 water_hartree_pb4_mp2.inp water_hartree_pb4_mp2 PB4-D" \
    "hydrogen_pb5 water_hartree_pb5_mp2.inp water_hartree_pb5_mp2 PB5-D"; do
    read -r case_name input base basis_name <<<"$specification"
    case_dir="$result_dir/$case_name"
    cp "$data_dir/BASIS" "$data_dir/water.xyz" "$data_dir/$input" "$case_dir/"
    (
      cd "$case_dir"
      AGAVE_BASIS="$case_dir/BASIS" OMP_NUM_THREADS=1 \
        "$binary" "$case_dir/$input" >stdout.log 2>stderr.log
    )
    python3 - "$case_dir" "$base" "$basis_name" <<'PY'
import csv
import pathlib
import sys

root = pathlib.Path(sys.argv[1])
base = sys.argv[2]
basis_name = sys.argv[3]
with (root / f"{base}_mp2_summary.csv").open(newline="") as stream:
    rows = list(csv.DictReader(stream))
sectors = {row["sector"]: row for row in rows}
if set(sectors) != {"ee", "pp", "ep", "TOTAL"}:
    raise SystemExit("HYDROGEN-Hartree sector set is incomplete")
if sectors["pp"]["model"] != "HYDROGEN_HARTREE_DISTINGUISHABLE":
    raise SystemExit("HYDROGEN-Hartree pp model is wrong")
if sectors["ep"]["model"] != "ELECTRON_HYDROGEN_HARTREE_DISTINGUISHABLE":
    raise SystemExit("HYDROGEN-Hartree ep model is wrong")
parts = sum(float(sectors[key]["energy_hartree"]) for key in ("ee", "pp", "ep"))
if abs(parts - float(sectors["TOTAL"]["energy_hartree"])) > 1.0e-12:
    raise SystemExit("HYDROGEN-Hartree sector sum mismatch")
if float(sectors["pp"]["energy_hartree"]) >= 0.0 or float(sectors["ep"]["energy_hartree"]) >= 0.0:
    raise SystemExit("HYDROGEN-Hartree pp/ep diagnostic energies are not negative")
with (root / f"{base}_mp2_pair_contributions.csv").open(newline="") as stream:
    pairs = list(csv.DictReader(stream))
pp = [row for row in pairs if row["sector"] == "pp"]
if not pp or not all("H_BLOCK_" in row["species_a"] and "H_BLOCK_" in row["species_b"] for row in pp):
    raise SystemExit("HYDROGEN-Hartree pp pairs do not identify distinct blocks")
with (root / f"{base}_mp2_amplitudes.csv").open(newline="") as stream:
    amplitudes = list(csv.DictReader(stream))
if any(row["prefactor"] != "1" for row in amplitudes if row["sector"] in {"pp", "ep"}):
    raise SystemExit("distinguishable HYDROGEN-Hartree amplitudes acquired a 1/4 prefactor")
print(f"HYDROGEN-Hartree {basis_name} ee/pp/ep decomposition: PASS")
print(f"HYDROGEN-Hartree {basis_name} distinguishable block IDs and unit prefactor: PASS")
PY
  done

  if [[ -n "${AGAVE_BASELINE_EXECUTABLE:-}" ]]; then
    for case_dir in "$result_dir/baseline_new_hydrogen" "$result_dir/baseline_old_hydrogen"; do
      cp "$data_dir/BASIS" "$data_dir/water.xyz" "$data_dir/water_hartree_baseline.inp" "$case_dir/"
    done
    (
      cd "$result_dir/baseline_new_hydrogen"
      AGAVE_BASIS="$result_dir/baseline_new_hydrogen/BASIS" OMP_NUM_THREADS=1 \
        "$binary" "$result_dir/baseline_new_hydrogen/water_hartree_baseline.inp" >stdout.log 2>stderr.log
    )
    (
      cd "$result_dir/baseline_old_hydrogen"
      AGAVE_BASIS="$result_dir/baseline_old_hydrogen/BASIS" OMP_NUM_THREADS=1 \
        "$baseline_binary" "$result_dir/baseline_old_hydrogen/water_hartree_baseline.inp" >stdout.log 2>stderr.log
    )
    compare_scf_baseline "$result_dir/baseline_new_hydrogen" "$result_dir/baseline_old_hydrogen" water_hartree_baseline HYDROGEN-Hartree
  else
    echo "Pristine HYDROGEN-Hartree baseline comparison: SKIP (set AGAVE_BASELINE_EXECUTABLE)"
  fi
else
  echo "HYDROGEN-Hartree PB4/PB5 tests: SKIP (set AGAVE_NUCLEAR_BASIS to PB45_AGAVE)"
fi

echo "Multicomponent results: $result_dir"
