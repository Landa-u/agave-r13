#!/usr/bin/env python3
"""Gate U3b-1c: MATRIX_DIAGNOSTICS CYCLE records orthonormality/idempotency/symmetry every cycle; FINAL (default) leaves scf_cycles unchanged."""
import csv,os,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
EXE=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch/agave_batch').resolve()
WORK=Path(tempfile.mkdtemp(prefix='agave-matrix-diag-'))
DATA=ROOT/'tests/mp2/multicomponent/data'
def run(name,extra):
    w=WORK/name;w.mkdir();shutil.copy(DATA/'BASIS',w/'BASIS');(w/'mol.xyz').write_text('1\nO\nO 0 0 0\n')
    (w/'job.inp').write_text(f'GEOMETRY XYZ mol.xyz\nBASIS ELECTRON MINIMAL-MC-MP2\nSCF Hartree-Fock\nREFERENCE R\nTOLERANCE 1e-8\nMAX_CYCLES 200\nQUANTUM_HYDROGENS NONE\nGAS ELECTRON ALPHA 4\nGAS ELECTRON BETA 4\nMP2 OFF\n{extra}OUTPUT result\nEND\n')
    p=subprocess.run([str(EXE),'job.inp'],cwd=w,env=dict(os.environ,OMP_NUM_THREADS='1',AGAVE_BASIS=str(w/'BASIS')),text=True,capture_output=True,timeout=600)
    return w,p
def cols(w):
    rows=list(csv.reader((w/'result.certification.csv').read_text().splitlines()[2:]))
    d={}
    for r in rows:
        if len(r)>6 and r[5].startswith('scf_cycles.'): d.setdefault(r[5][11:],[]).append(r[6])
    return d
NEW=('orthonormality_error','idempotency_error','symmetry_error')
w,p=run('final','');assert p.returncode==0,p.stderr;d=cols(w)
assert not any(k in d for k in NEW),'FINAL must not add columns'
w,p=run('final2','MATRIX_DIAGNOSTICS FINAL\n');assert p.returncode==0;assert not any(k in cols(w) for k in NEW)
print('FINAL (default): scf_cycles unchanged: PASS',flush=True)
w,p=run('cycle','MATRIX_DIAGNOSTICS CYCLE\n');assert p.returncode==0,p.stderr;d=cols(w)
n=len(d['total_energy']);assert n>2
for k in NEW:
    assert len(d[k])==n,(k,len(d[k]),n)
    assert all(float(x)>=0 for x in d[k]),k
assert float(d['orthonormality_error'][-1])<1e-6 and float(d['idempotency_error'][-1])<1e-4
print('CYCLE: three matrix errors recorded in each of %d cycles, small at convergence: PASS'%n,flush=True)
def last_criteria(mode): # matrix errors reported by scf_criteria in the last cycle of a run that hits MAX_CYCLES
    w,p=run('fail'+mode,f'MAX_CYCLES 3\nMATRIX_DIAGNOSTICS {mode}\n')
    rows=[r for r in csv.reader((w/'result.certification.csv').read_text().splitlines()[2:]) if len(r)>11 and r[5]=='scf_criteria.value']
    last={r[11]:r[6] for r in rows if r[0]==rows[-1][0]}
    return [last[f'term={k};'] for k in ('orthonormality','idempotency','symmetry')]
f,c=last_criteria('FINAL'),last_criteria('CYCLE');assert f==c,(f,c)
print('failed run: final matrix errors identical in FINAL and CYCLE: PASS',flush=True)
w,p=run('bad','MATRIX_DIAGNOSTICS SOMETIMES\n');assert 'AGAVE INPUT ERROR' in p.stdout+p.stderr,(p.stdout[-300:])
print('invalid value refused: PASS')
