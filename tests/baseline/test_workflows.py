#!/usr/bin/env python3
"""End-to-end checks for unified results, retained failures and relaxed scans."""
import csv
import io
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[2]
EXE = Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'build/batch/agave_batch').resolve()
WORK = Path(tempfile.mkdtemp(prefix='agave-baseline-tests-'))
ENV = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')

def run(name, extra='', mp2=False, geometry=None, populations=(1,1)):
    folder=WORK/name
    folder.mkdir()
    shutil.copy(ROOT/'tests/mp2/integration/data/BASIS',folder/'BASIS')
    (folder/'mol.xyz').write_text(geometry or '2\nH2\nH 0 0 0\nH 0 0 0.74\n')
    (folder/'job.inp').write_text(f'''GEOMETRY XYZ mol.xyz
QUANTUM_HYDROGENS NONE
BASIS ELECTRON REGRESSION-S
GAS ELECTRON ALPHA {populations[0]}
GAS ELECTRON BETA {populations[1]}
SCF Hartree-Fock
REFERENCE {'R' if populations[0]==populations[1] else 'U'}
TOLERANCE 1e-10
RESIDUAL_TOLERANCE 1e-8
DENSITY_TOLERANCE 1e-8
MAX_CYCLES 150
MP2 {'ON' if mp2 else 'OFF'}
MP2_CONTACT NONE
OUTPUT result
{extra}
END
''')
    result=subprocess.run([str(EXE),'job.inp'],cwd=folder,env=dict(ENV,AGAVE_BASIS=str(folder/'BASIS')),text=True,capture_output=True,timeout=180)
    (folder/'console.log').write_text(result.stdout+result.stderr)
    assert result.returncode==0, result.stderr
    actual={p.name for p in folder.glob('*.csv')}
    assert actual=={'result.energy.csv','result.timers.csv','result.certification.csv'}, actual
    text=(folder/'result.agvchk').read_text()
    assert text.startswith('AGAVE_VISUAL_CHECKPOINT 12\nAGAVE_VERSION R10.1\n')
    assert 'RUN_ARCHIVE 2\n' in text
    for section in ('scf','angular','properties','opt','timers','conditions'):
        report=folder/f'result.{section}.tex'
        assert report.exists() and 'AGAVE version:' in report.read_text(), report
    energy=table(folder/'result.energy.csv')
    assert energy and all(math.isfinite(float(r['E_total_Eh'])) for r in energy)
    for row in energy:
        if row['scope']=='SCF':
            terms=[float(value) for key,value in row.items() if key.endswith('_Eh') and key!='E_total_Eh' and value]
            assert abs(sum(terms)-float(row['E_total_Eh']))<1e-10, row
    return folder,result.stdout+result.stderr,energy

def table(path):
    lines=path.read_text().splitlines()
    assert lines[0].startswith('model,')
    sizes=[len(row) for row in csv.reader(lines)]
    assert len(set(sizes))==1, (path,sizes[:8])
    return list(csv.DictReader(lines[1:]))

hf,_,rows=run('hf')
assert abs(float(rows[-1]['E_total_Eh'])+0.5361627550624597)<1e-12
print('HF energy and Hamiltonian decomposition: PASS',flush=True)
mp,_,rows=run('mp2',mp2=True)
reference=list(csv.DictReader((ROOT/'tests/mp2/reference_outputs/h2_r/h2_r_mp2_mp2_summary.csv').open()))[-1]
assert abs(float(rows[-1]['E_total_Eh'])-float(reference['mp2_energy_hartree']))<1e-11
assert 'RUN AS DIAGNOSTIC was not enabled' not in (mp/'result_mp2_report.txt').read_text()
print('MP2 reference and unconditional retention: PASS',flush=True)

folder,log,rows=run('scan_hf','SCAN_DISTANCE 1 2 0.7 0.9 3\nOPT_MAX_CYCLES 12')
assert 'SCAN STATUS: completed' in log, log[-2500:]
cert=table(folder/'result.certification.csv')
requested=[r for r in cert if r['criterion']=='scan_points.requested']
achieved=[r for r in cert if r['criterion']=='scan_points.achieved']
assert len(requested)==len(achieved)==3
assert all(abs(float(a['value'])-float(b['value']))<1e-7 for a,b in zip(requested,achieved))
assert len({r['scan_point'] for r in rows if r['scope']=='OPT'})==3
assert 'analytical four-centre ERI raising/lowering recurrence' in (folder/'result.agvchk').read_text()
assert 'scan\\_points' in (folder/'result.opt.tex').read_text()   # SCAN writes its tables to the .opt.tex
print('Relaxed HF distance scan uses analytical derivatives: PASS',flush=True)

folder,log,rows=run('scan_mp2','SCAN_DISTANCE 1 2 0.7 0.9 3\nOPT_MAX_CYCLES 12',mp2=True)
# An incomplete gradient no longer blocks OPT; the run says which terms are omitted and is not definitive.
assert 'SCAN STATUS: completed' in log and 'the gradient omits terms' in log and 'force_converged_partial_gradient' in log,log[-2500:]
assert 'mp2_correlation_gradient' in (folder/'result.agvchk').read_text(),'missing term not recorded'
assert not [r for r in rows if r['scope']=='OPT' and r.get('certified')=='1']
print('MP2 relaxed scan runs with a partial gradient, flags it and records the missing term: PASS',flush=True)

folder,log,rows=run('opt_hf','OPT ON\nOPT_MAX_CYCLES 100\nOPT_STEP 0.1')
assert 'OPT STATUS: CONVERGED' in log,log[-2000:]
opt=[float(r['E_total_Eh']) for r in rows if r['scope']=='OPT']
assert opt and opt[-1]<opt[0]
print('Unconstrained HF optimization lowers energy and converges: PASS',flush=True)

folder,log,rows=run('scan_2d','SCAN_DISTANCE 1 2 0.8 0.9 2\nSCAN_ANGLE 1 2 3 90 100 2\nOPT_MAX_CYCLES 100\nOPT_STEP 0.15',
    geometry='3\nH3+\nH 0 0 0\nH 0.8 0 0\nH 0.8 0.8 0\n')
assert 'SCAN STATUS: completed' in log,log[-2500:]
cert=table(folder/'result.certification.csv')
checks=[r for r in cert if r['criterion']=='scan_points.residual']
assert len(checks)==8 and all(float(r['value'])<1e-7 for r in checks)
print('Relaxed 2D distance/angle scan with a free remaining bond: PASS',flush=True)
print('Artifacts:',WORK,flush=True)
