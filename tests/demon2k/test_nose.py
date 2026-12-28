#!/usr/bin/env python3
"""Gate demon2k-3: Nose-Hoover chain (src/NoseHoover.h) around the velocity Verlet of src/MD.h, with its conserved quantity.
Usage: test_nose.py [build dir with the batch objects]"""
import csv,os,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
STO=os.environ.get('AGAVE_BASIS') or str(ROOT.parents[1]/'Nagual/BASIS')   # STO-3G: deMon2k library
BUILD=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch').resolve()
WORK=Path(tempfile.mkdtemp(prefix='agave-nose-'))
objs=[str(o) for o in sorted(BUILD.glob('*.o')) if o.name!='main.o']
cmd=['g++','-std=gnu++11','-O2','-fopenmp','-DBATCH','-DAGAVE_OPENMP','-I',str(ROOT/'src'),str(ROOT/'tests/demon2k/md_run.cpp')]+objs+['-llapacke','-llapack','-lblas','-o',str(WORK/'md_run')]
for attempt in range(3):   # this machine's g++ crashes at random
    p=subprocess.run(cmd,text=True,capture_output=True)
    if p.returncode==0: break
assert p.returncode==0,p.stderr[-2000:]
SCF='SCF Hartree-Fock\nTOLERANCE 1e-11\nRESIDUAL_TOLERANCE 1e-9\nDENSITY_TOLERANCE 1e-9\nMAX_CYCLES 200\nOUTPUT result\nEND\n'
H2=('2\nH2\nH 0 0 0\nH 0 0 0.9\n','QUANTUM_HYDROGENS NONE\nBASIS ELECTRON REGRESSION-S\nGAS ELECTRON ALPHA 1\nGAS ELECTRON BETA 1\n','tests/mp2/integration/data/BASIS')
# Geometry of the deMon2k reference run h2o_nvt (fichas/demon2k-md.md, section 7)
WATER=('3\nwater\nO 0.0 0.0 0.1173\nH 0.0 0.7572 -0.4692\nH 0.0 -0.7572 -0.4692\n','QUANTUM_HYDROGENS NONE\nBASIS ELECTRON STO-3G\nGAS ELECTRON ALPHA 5\nGAS ELECTRON BETA 5\n',STO)
def run(name,system,steps,dt,T,seed,*extra,expect_ok=True):
    xyz,inp,basis=system
    w=WORK/name;w.mkdir();shutil.copy(ROOT/basis,w/'BASIS');(w/'mol.xyz').write_text(xyz);(w/'job.inp').write_text('GEOMETRY XYZ mol.xyz\n'+inp+SCF)
    p=subprocess.run([str(WORK/'md_run'),'job.inp',str(steps),str(dt),str(T),str(seed),*extra],cwd=w,env=dict(os.environ,OMP_NUM_THREADS='1',AGAVE_BASIS=str(w/'BASIS')),text=True,capture_output=True,timeout=3600)
    assert (p.returncode==0)==expect_ok,(name,p.stdout[-1500:],p.stderr[-1500:])
    if not expect_ok: return p.stdout,None
    out={l.split()[0]:l.split()[1] for l in p.stdout.splitlines() if l.split() and l.split()[0]=='DOF'}
    return out,[{k:float(v) for k,v in r.items()} for r in csv.DictReader((w/'md_steps.csv').read_text().splitlines())]
drift=lambda rows:max(abs(r['conserved_drift_Eh']) for r in rows)

# The chain alone against the first step of h2o_nvt (section 7, block B of the sheet). deMon2k halves Q1, so the driver halves it too.
q1,q2,xi1,xi2,vxi2,T=map(float,subprocess.run([str(WORK/'md_run'),'chain'],text=True,capture_output=True).stdout.split()[1:])
assert abs(q1-91.5256)<2e-4 and abs(q2-20.3390)<1e-4,(q1,q2)
assert abs(xi1-2.03663e-3)<2e-8 and abs(T-420.716195)<2e-5 and abs(xi2+1.0006e-2)<1e-6 and abs(vxi2+9.695e-4)<1e-7,(xi1,T,xi2,vxi2)
print(f'Chain alone, first step of deMon2k h2o_nvt (with its halved Q1): Q1 = {q1:.4f}, Q2 = {q2:.4f}, xi1 = {xi1:.5e}, T = {T:.6f} K, xi2 = {xi2:.4e}, v_xi2 = {vxi2:.3e}: PASS',flush=True)

# H2 released from 0.9 A with the bath at 300 K, 20 fs with two time steps: the error of the conserved quantity is second order
o,a=run('h2_dt005',H2,400,0.05,300,7,'nhc=3'); o,b=run('h2_dt01',H2,200,0.1,300,7,'nhc=3')
ratio=drift(b)/drift(a)
moved=max(abs(r['drift_Eh']) for r in a)
assert drift(a)<5e-4 and 3.6<ratio<4.4 and moved>20*drift(a),(drift(a),drift(b),ratio,moved)
print(f'H2 NVT 20 fs: conserved quantity within {drift(a):.1e} Eh at 0.05 fs and {ratio:.2f} times that at 0.1 fs, while K + V moves {moved:.1e} Eh: PASS',flush=True)

# Water as in h2o_nvt: 300 K, 3 links, 1500 cm-1, 200 steps of 0.5 fs
o,r=run('water_nvt',WATER,200,0.5,300,11,'nhc=3','freq=1500')
n=len(r); mean=sum(x['conserved_Eh'] for x in r)/n
slope=sum((i-(n-1)/2)*(x['conserved_Eh']-mean) for i,x in enumerate(r))/sum((i-(n-1)/2)**2 for i in range(n))
spread=max(x['conserved_Eh'] for x in r)-min(x['conserved_Eh'] for x in r)
moved=max(x['total_Eh'] for x in r)-min(x['total_Eh'] for x in r)
Tmean=sum(x['temperature_K'] for x in r[1:])/(n-1)
# the bath is counted once: what K + V changed, less the heat, is the error of the integrator
once=max(abs(x['drift_Eh']-x['bath_heat_Eh']) for x in r)
assert o['DOF']=='3' and spread<3e-4 and abs(slope)*n<1e-4 and moved>10*spread and once<3e-4,(o,spread,slope,moved,once)
heat=max(abs(x['bath_heat_Eh']) for x in r)
assert heat>10*once,(heat,once)   # counted twice, the difference would be of the size of the heat
assert max(x['linear_momentum_au'] for x in r)<1e-7 and max(x['angular_momentum_au'] for x in r)<1e-6
assert 150<Tmean<450,Tmean   # 3 degrees of freedom, 100 fs: not a test of canonical sampling
print(f'Water NVT 100 fs: conserved quantity in a range of {spread:.1e} Eh with a fitted trend of {slope*n:.1e} Eh over the run (deMon2k h2o_nvt, VWN with 9 degrees of freedom: 2.8e-4 and 3.4e-6), K + V moves {moved:.1e} Eh, <T> = {Tmean:.0f} K, P and L stay zero: PASS',flush=True)

# No links or no frequency: refused
for i,(T,bad) in enumerate(((300,('nhc=0',)),(300,('nhc=3','freq=0')),(0,('nhc=3',)))):
    out,_=run(f'bad{i}',H2,1,0.1,T,7,*bad,expect_ok=False)
    assert 'FAILURE invalid_thermostat' in out,out
print('A chain with no links, zero frequency or zero temperature is refused: PASS',flush=True)
