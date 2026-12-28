#!/usr/bin/env bash
# Phases A/B of the proton propagator: unit tests plus the real batch parser.
set -euo pipefail
project_dir="$(cd "$(dirname "$0")/../.." && pwd)"
data_dir="$project_dir/tests/propagator/data"
binary=${1:-"$project_dir/src/build-batch/agave_batch"}
work=$(mktemp -d "${TMPDIR:-/tmp}/agave-propagator.XXXXXX")

g++ -std=gnu++11 -Wall -Wextra -pedantic -I"$project_dir/src" \
  "$project_dir/tests/propagator/test_propagator.cpp" \
  "$project_dir/src/Propagator.cpp" "$project_dir/src/PropagatorFock.cpp" "$project_dir/src/SpinCSF.cpp" \
  -llapacke -llapack -lblas -o "$work/test_propagator"
"$work/test_propagator" "$data_dir/h2o_h3o_propagator.inp"
g++ -std=gnu++11 -O2 -Wall -Wextra -pedantic -I"$project_dir/src" \
  "$project_dir/tests/propagator/test_lehmann.cpp" "$project_dir/src/PropagatorLehmann.cpp" \
  "$project_dir/src/Propagator.cpp" "$project_dir/src/SpinCSF.cpp" "$project_dir/src/Units.cpp" \
  -llapacke -llapack -lblas -o "$work/test_lehmann"
"$work/test_lehmann"

[[ -x "$binary" ]] || { echo "ERROR: batch executable not available: $binary" >&2; exit 2; }
mc="$project_dir/tests/mp2/multicomponent/data"
mkdir -p "$work/ok" "$work/bad"
cp "$mc/BASIS" "$mc/oxygen.xyz" "$data_dir/h2o_h3o_propagator.inp" "$work/ok/"
( cd "$work/ok" && AGAVE_BASIS="$work/ok/BASIS" OMP_NUM_THREADS=1 \
    "$binary" h2o_h3o_propagator.inp >stdout.log 2>stderr.log )

# Same input with a manual REMOVAL BETA route from the 2alpha0beta triplet.
cp "$mc/BASIS" "$mc/oxygen.xyz" "$work/bad/"
sed -e 's/^  ROUTE_MODE .*/  ROUTE_MODE MANUAL/' -e 's/^  PROCESS .*/  PROCESS BOTH/' \
    -e 's/^OUTPUT .*/PROPAGATOR_ROUTE {\n  ID BAD\n  INITIAL_STATE H2O_T1_M1\n  PROCESS REMOVAL\n  PARTICLE_SPIN BETA\n}\nOUTPUT bad/' \
    "$data_dir/h2o_h3o_propagator.inp" >"$work/bad/bad.inp"
! ( cd "$work/bad" && AGAVE_BASIS="$work/bad/BASIS" OMP_NUM_THREADS=1 \
    "$binary" bad.inp >stdout.log 2>stderr.log ) || { echo "ERROR: rc 0 on invalid input" >&2; exit 1; }

# Phase C batch: frozen-electron PROTON_CI, both processes.
mkdir -p "$work/lehmann"
cp "$mc/BASIS" "$mc/oxygen.xyz" "$work/lehmann/"
sed -e 's/^  CI_LEVEL .*/  CI_LEVEL                  PROTON_CI/' -e 's/^  PROCESS .*/  PROCESS                   BOTH/' \
    "$data_dir/h2o_h3o_propagator.inp" >"$work/lehmann/c.inp"
( cd "$work/lehmann" && AGAVE_BASIS="$work/lehmann/BASIS" OMP_NUM_THREADS=1 \
    "$binary" c.inp >stdout.log 2>stderr.log )

# Phase C refusals: an ADFT SCF labelled REFERENCE_METHOD HF, and an unwritable summary.
# nospec: only the spectrum target is blocked; the summary of an earlier run is removed all the same (Gate P3).
# nolog: the run log target is blocked on an early (non-HF) refusal.
mkdir -p "$work/dft" "$work/nowrite" "$work/nospec" "$work/nolog"
for d in dft nowrite nospec nolog; do cp "$mc/BASIS" "$mc/oxygen.xyz" "$work/$d/"; done
sed -e 's/^SCF .*/SCF Dirac-VWN/' "$work/lehmann/c.inp" >"$work/dft/c.inp"
cp "$work/dft/c.inp" "$work/nolog/c.inp"
cp "$work/lehmann/c.inp" "$work/nowrite/c.inp"
cp "$work/lehmann/c.inp" "$work/nospec/c.inp"
mkdir "$work/nowrite/h2o_h3o_propagator_propagator_summary.txt"
mkdir "$work/nospec/h2o_h3o_propagator_propagator_spectrum.csv"
echo "previous summary" >"$work/nospec/h2o_h3o_propagator_propagator_summary.txt"
mkdir "$work/nolog/h2o_h3o_propagator_propagator_run.log"
# symlink: a symlinked spectrum is a stale result like any other: the link goes, its target is not touched.
mkdir -p "$work/symlink"; cp "$mc/BASIS" "$mc/oxygen.xyz" "$work/lehmann/c.inp" "$work/symlink/"
echo "keep" >"$work/symlink/target.csv"
ln -s target.csv "$work/symlink/h2o_h3o_propagator_propagator_spectrum.csv"
for d in dft nowrite nospec nolog symlink; do
  ( cd "$work/$d" && AGAVE_BASIS="$work/$d/BASIS" OMP_NUM_THREADS=1 "$binary" c.inp >stdout.log 2>stderr.log ) || true
done

python3 - "$work" <<'PY'
import pathlib, sys
work = pathlib.Path(sys.argv[1])
out = (work/'ok'/'stdout.log').read_text()
err = (work/'ok'/'stderr.log').read_text()
assert 'INPUT ERROR' not in err, err
assert 'PROPAGATOR SOLVER: NOT_IMPLEMENTED' in out
lines = out.splitlines()
start = lines.index('PROPAGATOR ROUTES') + 2
routes = [l.split() for l in lines[start:start+8]]
expected = [
  ['R1','H2O_S0_M0','ADDITION','ALPHA','b+_alpha','2a1b','DOUBLET','S_TO_D','R2','READY'],
  ['R2','H2O_S0_M0','ADDITION','BETA','b+_beta','1a2b','DOUBLET','S_TO_D','R1','READY'],
  ['R3','H2O_T1_M1','ADDITION','ALPHA','b+_alpha','3a0b','QUARTET','T_TO_Q','R8','READY'],
  ['R4','H2O_T1_M1','ADDITION','BETA','b+_beta','2a1b','DOUBLET,QUARTET','T_TO_D,T_TO_Q','R7','READY'],
  ['R5','H2O_T1_M0','ADDITION','ALPHA','b+_alpha','2a1b','DOUBLET,QUARTET','T_TO_D,T_TO_Q','R6','READY'],
  ['R6','H2O_T1_M0','ADDITION','BETA','b+_beta','1a2b','DOUBLET,QUARTET','T_TO_D,T_TO_Q','R5','READY'],
  ['R7','H2O_T1_M-1','ADDITION','ALPHA','b+_alpha','1a2b','DOUBLET,QUARTET','T_TO_D,T_TO_Q','R4','READY'],
  ['R8','H2O_T1_M-1','ADDITION','BETA','b+_beta','0a3b','QUARTET','T_TO_Q','R3','READY']]
assert routes == expected, routes
assert lines[start+8] == 'PROPAGATOR SPIN ANALYSIS (S^2 diagonalized per spatial configuration)', lines[start+8]
for sector in ('1a1b','2a0b','0a2b','2a1b','1a2b','3a0b','0a3b'):
  assert any(l.split()[:1] == [sector] for l in lines), sector
bad_err = (work/'bad'/'stderr.log').read_text()
bad_out = (work/'bad'/'stdout.log').read_text()
assert 'PROPAGATOR_ROUTE BAD: REMOVAL BETA from H2O_T1_M1 requires N_beta > 0' in bad_err, bad_err
assert 'Cannot run SCF' in bad_out and 'SCF CYCLE' not in bad_out.upper()
print('Propagator batch parser: R1-R8 routes and N_sigma=0 rejection: PASS')
import re
lw = work/'lehmann'
lout = (lw/'stdout.log').read_text()
assert 'PROPAGATOR POSTPROCESS: Certified' in lout or 'PROPAGATOR POSTPROCESS: Warning' in lout, lout[-2000:]
summ = (lw/'h2o_h3o_propagator_propagator_summary.txt').read_text()
e_scf = float(re.search(r'E_SCF = (\S+) Ha', summ).group(1))
e_s0 = float(re.search(r'ROUTE R1 .*\n  initial: E = (\S+) Ha', summ).group(1))
assert e_s0 <= e_scf + 1e-10, (e_s0, e_scf)            # variational: reference det is in the CI space
assert re.search(r'add\+remove = I  \(pairs [1-9]', summ), summ
for err in re.findall(r'sum rule error (\S+)', summ): assert float(err) < 1e-10, err
assert 'FAILED' not in summ and 'PA_PER_POLE_EV' in summ
spec = (lw/'h2o_h3o_propagator_propagator_spectrum.csv').read_text().splitlines()
assert spec[1].startswith('omega_eV,R1') and len(spec) == 2 + 4001
log = (lw/'h2o_h3o_propagator_propagator_run.log').read_text()
assert 'total time' in log and 'ERI time' in log
print('Propagator phase C batch (PROTON_CI, variational, sum rules, outputs): PASS')
dout = (work/'dft'/'stdout.log').read_text()
assert 'PROPAGATOR POSTPROCESS: NOT RUN: SCF method' in dout, dout[-1500:]
assert not (work/'dft'/'h2o_h3o_propagator_propagator_summary.txt').exists()
assert not (work/'dft'/'h2o_h3o_propagator_propagator_spectrum.csv').exists()
nout = (work/'nowrite'/'stdout.log').read_text()
assert 'PROPAGATOR POSTPROCESS: FAILED: output write' in nout and 'POSTPROCESS: Certified' not in nout, nout[-1500:]
assert not (work/'nowrite'/'h2o_h3o_propagator_propagator_spectrum.csv').exists()
assert not list((work/'nowrite').glob('*.tmp'))
sout = (work/'nospec'/'stdout.log').read_text()
assert 'PROPAGATOR POSTPROCESS: FAILED: output write' in sout, sout[-1500:]
assert not (work/'nospec'/'h2o_h3o_propagator_propagator_summary.txt').exists()   # stale results never outlive a run
lout2 = (work/'nolog'/'stdout.log').read_text()
assert 'PROPAGATOR POSTPROCESS: FAILED: output write' in lout2, lout2[-1500:]
yw = work/'symlink'
assert 'PROPAGATOR POSTPROCESS: FAILED' not in (yw/'stdout.log').read_text()
assert not (yw/'h2o_h3o_propagator_propagator_spectrum.csv').is_symlink() and (yw/'target.csv').read_text() == 'keep\n'
assert (yw/'h2o_h3o_propagator_propagator_summary.txt').exists()
for d in ('nowrite','nospec','nolog','symlink'):
  assert not [f for f in (work/d).iterdir() if f.name.endswith(('.tmp','.prev'))], d
print('Propagator phase C refusals (non-HF SCF, unwritable outputs, rollback): PASS')
PY
