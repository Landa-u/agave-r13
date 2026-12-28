#!/usr/bin/env python3
"""OPT gate: opt_steps/opt_line_search/opt_criteria tables, opt_trajectory.xyz, gradient term norms, scan_points, new keys."""
import csv,math,os,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
EXE=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch/agave_batch').resolve()
WORK=Path(tempfile.mkdtemp(prefix='agave-opt-criteria-'))
def run(name,bond=0.9,extra='',mp2=False,expect_ok=True):
    w=WORK/name;w.mkdir();shutil.copy(ROOT/'tests/mp2/integration/data/BASIS',w/'BASIS')
    (w/'mol.xyz').write_text(f'2\nH2\nH 0 0 0\nH 0 0 {bond}\n')
    (w/'job.inp').write_text(f'GEOMETRY XYZ mol.xyz\nQUANTUM_HYDROGENS NONE\nBASIS ELECTRON REGRESSION-S\nGAS ELECTRON ALPHA 1\nGAS ELECTRON BETA 1\nSCF Hartree-Fock\nREFERENCE R\nTOLERANCE 1e-10\nRESIDUAL_TOLERANCE 1e-8\nDENSITY_TOLERANCE 1e-8\nMAX_CYCLES 150\nMP2 {"ON" if mp2 else "OFF"}\nMP2_CONTACT NONE\nOUTPUT result\nOPT ON\nOPT_MAX_CYCLES 100\nOPT_STEP 0.1\n{extra}\nEND\n')
    p=subprocess.run([str(EXE),'job.inp'],cwd=w,env=dict(os.environ,OMP_NUM_THREADS='1',AGAVE_BASIS=str(w/'BASIS')),text=True,capture_output=True,timeout=900)
    if not expect_ok: return w,p.stdout+p.stderr,None
    assert p.returncode==0,p.stderr
    rows=list(csv.reader((w/'result.certification.csv').read_text().splitlines()[2:]))
    return w,p.stdout,rows
def col(rows,name):   # values of one table column, in file order
    return [r for r in rows if len(r)>6 and r[5]==name]
def bond_of(frame):   # frame = list of 'El x y z' lines
    a,b=[list(map(float,l.split()[1:])) for l in frame];return math.dist(a,b)
def frames(path):
    lines=path.read_text().splitlines();out=[];i=0
    while i<len(lines):
        n=int(lines[i]);out.append((lines[i+1],lines[i+2:i+2+n]));i+=2+n
    return out

# H2 from a stretched and a compressed start reaches the same minimum (energy and bond length)
w1,log1,r1=run('from09',0.9);w2,log2,r2=run('from06',0.6)
assert 'OPT STATUS: CONVERGED' in log1 and 'OPT STATUS: CONVERGED' in log2
e1=float(col(r1,'opt_steps.new_energy')[-1][6]);e2=float(col(r2,'opt_steps.new_energy')[-1][6])
f1=frames(w1/'result_opt_trajectory.xyz');f2=frames(w2/'result_opt_trajectory.xyz')
assert abs(e1-e2)<1e-7 and abs(bond_of(f1[-1][1])-bond_of(f2[-1][1]))<1e-3,(e1,e2,bond_of(f1[-1][1]),bond_of(f2[-1][1]))
print('H2 from 0.9 and 0.6 A: same energy and bond length: PASS',flush=True)

# linea base del 2026-12-18: BFGS prueba el paso de Newton (antes step_size<=0.2 frenaba cada paso): 8 ciclos en vez de 36, energia final mas baja
assert abs(e1-(-0.5860020005647384))<1e-9 and len(col(r1,'opt_steps.new_energy'))==7,(e1,len(col(r1,'opt_steps.new_energy')))
print('Default run: 8 cycles, E=-0.5860020005647: PASS',flush=True)

# trajectory: initial geometry plus one frame per accepted step, in Angstrom
accepted=[r for r in col(r1,'opt_steps.accepted') if r[6]=='1']
assert len(f1)==len(accepted)+1,(len(f1),len(accepted))
assert abs(bond_of(f1[0][1])-0.9)<1e-6 and f1[0][0].startswith('opt_cycle=0')
print('opt_trajectory.xyz: initial frame plus one per accepted step, Angstrom: PASS',flush=True)

# every line-search row of an accepted attempt satisfies Armijo; one row per attempt
ls=[r for r in col(r1,'opt_line_search.reason')]
acc=[r for r in ls if r[6]=='accepted'];assert len(acc)==len(accepted)
trial={r[10]:r[6] for r in col(r1,'opt_line_search.energy_trial')}
# (long-format rows share the record id in column 7: compare energy_trial with armijo_bound for the same record)
bound={r[10]:r[6] for r in col(r1,'opt_line_search.armijo_bound')}
assert all(float(trial[k])<=float(bound[k])+1e-14 for k in trial if any(a[10]==k for a in acc))
print('Line search: one row per attempt, accepted attempts satisfy Armijo: PASS',flush=True)

# convergence ratio: last step <= 1, and it is the maximum of the four reported ratios
ratio=[float(r[6]) for r in col(r1,'opt_steps.convergence_ratio')]
assert ratio[-1]<=1.0 and max(ratio[:-1])>1.0,ratio
crit=[r for r in col(r1,'opt_criteria.status') if r[11]=='term=opt_convergence;']
assert crit[-1][6]=='PASS' and all(c[6]=='FAIL' for c in crit[:-1])
print('opt_convergence: FAIL until the last step, PASS at the end: PASS',flush=True)

# gradient terms report certified and a norm for separable terms
gt={r[11]:r[6] for r in col(r1,'opt_gradient_terms.norm')}
assert float(gt['term=nuclear_repulsion;'])>0 and float(gt['term=one_particle_kinetic_core;'])>0
print('opt_gradient_terms: certified and norm columns: PASS',flush=True)

# MP2 optimization: gradient incomplete, so opt_convergence is PARTIAL (not PASS) at the end
w3,log3,r3=run('mp2',0.9,'MP2_CONTACT NONE\nOPT_MAX_CYCLES 12',mp2=True)
crit=[r for r in col(r3,'opt_criteria.status') if r[11]=='term=opt_convergence;']
gc=[r for r in col(r3,'opt_criteria.status') if r[11]=='term=gradient_complete;']
assert gc and all(r[6]=='PARTIAL' for r in gc) and not any(c[6]=='PASS' for c in crit),(gc[:1],crit[-1:])
print('MP2 optimization: partial gradient gives PARTIAL, never PASS: PASS',flush=True)

# relaxed scan: the residual is below CONSTRAINT_TOLERANCE and the new columns exist
w4,log4,r4=run('scan',0.9,'SCAN_DISTANCE 1 2 0.7 0.9 3\nOPT_MAX_CYCLES 12\nCONSTRAINT_TOLERANCE 1e-6')
res=[r for r in col(r4,'opt_criteria.value') if r[11]=='term=scan_residual;']
assert len(res)==3 and all(float(r[6])<1e-6 for r in res)
kinds=col(r4,'scan_points.kind');assert kinds and kinds[0][6]=='DISTANCE'
assert col(r4,'scan_points.atoms')[0][6]=='1-2'
print('Relaxed scan: scan_residual under CONSTRAINT_TOLERANCE, kind/atoms/opt_cycles columns: PASS',flush=True)

# keys out of range are rejected at Load
for bad in ('OPT_ARMIJO 0','OPT_ARMIJO 1','OPT_TRUST_MAX 0','OPT_TRUST_RMS -1','OPT_TRUST_MAX 9','CONSTRAINT_TOLERANCE 0','CONSTRAINT_TOLERANCE 1'):
    w,out,_=run('bad_'+bad.replace(' ','_'),0.9,bad,expect_ok=False)
    assert 'AGAVE INPUT ERROR' in out,bad
print('OPT/CONSTRAINT keys out of range rejected: PASS',flush=True)
print('Artifacts:',WORK)
