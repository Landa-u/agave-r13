#!/usr/bin/env python3
"""SCF gate: new keys, <S^2> per species, theory profiles (HF vs ADFT) of the certification criteria."""
import csv,os,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
EXE=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch/agave_batch').resolve()
WORK=Path(tempfile.mkdtemp(prefix='agave-scf-criteria-'))
DATA=ROOT/'tests/mp2/multicomponent/data'
def run(name,xyz,method,ea,eb,ref,extra='',expect_ok=True,proton=None):
    w=WORK/name;w.mkdir();shutil.copy(DATA/'BASIS',w/'BASIS');(w/'mol.xyz').write_text(xyz)
    gas=f'GAS ELECTRON ALPHA {ea}\nGAS ELECTRON BETA {eb}\n'+(f'BASIS PROTON MINIMAL-MC-MP2\nGAS PROTON ALPHA {proton[0]}\nGAS PROTON BETA {proton[1]}\n' if proton else '')
    (w/'job.inp').write_text(f'GEOMETRY XYZ mol.xyz\nBASIS ELECTRON MINIMAL-MC-MP2\nSCF {method}\nREFERENCE {ref}\nTOLERANCE 1e-8\nRESIDUAL_TOLERANCE 1e-5\nDENSITY_TOLERANCE 1e-4\nDIIS ON\nDAMPING ON\nMIXING 0.15\nMAX_CYCLES 200\nQUANTUM_HYDROGENS NONE\n{gas}MP2 OFF\n{extra}\nOUTPUT result\nEND\n')
    p=subprocess.run([str(EXE),'job.inp'],cwd=w,env=dict(os.environ,OMP_NUM_THREADS='1',AGAVE_BASIS=str(w/'BASIS')),text=True,capture_output=True,timeout=600)
    if expect_ok:
        assert p.returncode==0,p.stderr
        rows=list(csv.reader((w/'result.certification.csv').read_text().splitlines()[2:]))
        return w,p.stdout,rows
    return w,p.stdout+p.stderr,None
def last(rows,table,term):   # last-cycle value and status of a scf_criteria term
    v=[r for r in rows if len(r)>11 and r[5]=='scf_criteria.value' and r[11]==f'term={term};']
    s=[r for r in rows if len(r)>11 and r[5]=='scf_criteria.status' and r[11]==f'term={term};']
    return (float(v[-1][6]),s[-1][6]) if v else None
O='1\nO\nO 0 0 0\n'
H='1\nH\nH 0 0 0\n'

# H doublet (UHF): <S^2> = 0.75 exactly; the contamination row is INFO
w,out,rows=run('h_doublet',H,'Hartree-Fock',1,0,'U')
v,s=last(rows,'scf_criteria','spin_squared.ELECTRON_0');assert abs(v-0.75)<1e-8 and s=='INFO',(v,s)
print('<S^2> of the H doublet is 0.75: PASS',flush=True)

# closed shell with R: <S^2> = 0; HF profile has no ADFT criteria, rows or columns
w,out,rows=run('o_closed_hf',O,'Hartree-Fock',4,4,'R')
v,s=last(rows,'scf_criteria','spin_squared.ELECTRON_0');assert abs(v)<1e-8,(v,s)
assert last(rows,'scf_criteria','adft_fit') is None and last(rows,'scf_criteria','adft_minmax') is None
assert not any(r[5] in ('scf_cycles.adft_fit_pass','scf_cycles.adft_minmax_pass') for r in rows if len(r)>5)
for t in ('thermodynamic_change','global_residual','block_residual','density_guard','orthonormality','idempotency','symmetry'):
    assert last(rows,'scf_criteria',t)[1]=='PASS',t
print('Closed shell R: <S^2>=0; HF profile omits ADFT criteria, shows the matrix criteria: PASS',flush=True)

# ADFT profile: ADFT criteria present, <S^2> labelled as the Kohn-Sham determinant
w,out,rows=run('o_closed_adft',O,'Dirac-VWN',4,4,'R')
assert last(rows,'scf_criteria','adft_fit') and last(rows,'scf_criteria','adft_minmax')
assert any('Kohn-Sham determinant' in r[9] for r in rows if len(r)>9 and r[5]=='scf_criteria.unit' and 'spin_squared' in r[11])
print('ADFT profile: ADFT criteria present, Kohn-Sham label on <S^2>: PASS',flush=True)

# contamination above the tolerance is PARTIAL (never FAIL) and warns on the console; the run still succeeds
w,out,rows=run('oh_partial','2\nOH\nO 0 0 0\nH 0 0 1.5\n','Hartree-Fock',5,4,'U','SPIN_CONTAMINATION_TOLERANCE 1e-5')
v,s=last(rows,'scf_criteria','spin_contamination.ELECTRON_0');assert v>1e-5 and s=='PARTIAL',(v,s)
assert 'SPIN CONTAMINATION' in out
print('Contamination above SPIN_CONTAMINATION_TOLERANCE: PARTIAL with warning: PASS',flush=True)

# the global proton species (PROTON branch) with one alpha proton is a doublet
w,out,rows=run('proton_doublet',(DATA/'oxygen.xyz').read_text(),'Hartree-Fock',4,4,'U',proton=(1,0))
tags=[r[11] for r in rows if len(r)>11 and r[5]=='scf_criteria.value' and r[11].startswith('term=spin_squared.PROTON')]
assert tags,'no proton <S^2> row'
v,s=last(rows,'scf_criteria',tags[-1][5:-1]);assert abs(v-0.75)<1e-8,(v,s)
print('Proton species, 1 alpha: <S^2>=0.75: PASS',flush=True)

# SCF_STREAK changes the certification streak
w,out,rows=run('streak',O,'Hartree-Fock',4,4,'R','SCF_STREAK 4')
st=[int(r[6]) for r in rows if len(r)>6 and r[5]=='scf_cycles.convergence_streak']
assert max(st)>=4,st
print('SCF_STREAK 4 requires four consecutive passes: PASS',flush=True)

# out-of-range keys are rejected at Load
for bad in ('SCF_STREAK 0','SCF_STREAK 2.5','ORTHONORMALITY_TOLERANCE 0','IDEMPOTENCY_TOLERANCE 0.5','SYMMETRY_TOLERANCE -1','SPIN_CONTAMINATION_TOLERANCE 0'):
    w,out,_=run('bad_'+bad.replace(' ','_'),H,'Hartree-Fock',1,0,'U',bad,expect_ok=False)
    assert 'AGAVE INPUT ERROR' in out,bad
print('SCF criteria keys out of range rejected: PASS',flush=True)
print('Artifacts:',WORK)
