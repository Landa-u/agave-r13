#!/usr/bin/env python3
"""Gate demon2k-2: NVE molecular dynamics (src/MD.h), velocity Verlet on the energy + gradient contract.
Usage: test_md.py [build dir with the batch objects]"""
import csv,os,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
STO=os.environ.get('AGAVE_BASIS') or str(ROOT.parents[1]/'Nagual/BASIS')   # STO-3G: deMon2k library
BUILD=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch').resolve()
WORK=Path(tempfile.mkdtemp(prefix='agave-md-'))
objs=[str(o) for o in sorted(BUILD.glob('*.o')) if o.name!='main.o']
cmd=['g++','-std=gnu++11','-O2','-fopenmp','-DBATCH','-DAGAVE_OPENMP','-I',str(ROOT/'src'),str(ROOT/'tests/demon2k/md_run.cpp')]+objs+['-llapacke','-llapack','-lblas','-o',str(WORK/'md_run')]
for attempt in range(3):   # this machine's g++ crashes at random
    p=subprocess.run(cmd,text=True,capture_output=True)
    if p.returncode==0: break
assert p.returncode==0,p.stderr[-2000:]
SCF='SCF Hartree-Fock\nTOLERANCE 1e-11\nRESIDUAL_TOLERANCE 1e-9\nDENSITY_TOLERANCE 1e-9\nMAX_CYCLES 200\nOUTPUT result\nEND\n'
H2=('2\nH2\nH 0 0 0\nH 0 0 0.9\n','QUANTUM_HYDROGENS NONE\nBASIS ELECTRON REGRESSION-S\nGAS ELECTRON ALPHA 1\nGAS ELECTRON BETA 1\n','tests/mp2/integration/data/BASIS')
# Geometry of the deMon2k reference run (fichas/demon2k-md.md, section 7); STO-3G comes from the installed library, as in tests/proton_grid
WATER=('3\nwater\nO 0.0 0.0 0.1173\nH 0.0 0.7572 -0.4692\nH 0.0 -0.7572 -0.4692\n','QUANTUM_HYDROGENS NONE\nBASIS ELECTRON STO-3G\nGAS ELECTRON ALPHA 5\nGAS ELECTRON BETA 5\n',STO)
def run(name,system,steps,dt,T=300,seed=7,*extra,files={},scf=SCF,expect_ok=True):
    xyz,inp,basis=system
    w=WORK/name;w.mkdir();shutil.copy(ROOT/basis,w/'BASIS');(w/'mol.xyz').write_text(xyz);(w/'job.inp').write_text('GEOMETRY XYZ mol.xyz\n'+inp+scf)
    for f,text in files.items(): (w/f).write_text(text)
    p=subprocess.run([str(WORK/'md_run'),'job.inp',str(steps),str(dt),str(T),str(seed),*extra],cwd=w,env=dict(os.environ,OMP_NUM_THREADS='1',AGAVE_BASIS=str(w/'BASIS')),text=True,capture_output=True,timeout=1800)
    assert (p.returncode==0)==expect_ok,(name,p.stdout[-1500:],p.stderr[-1500:])
    if not expect_ok: return w,p.stdout,None
    out={l.split()[0]:l.split()[1] for l in p.stdout.splitlines() if l.split() and l.split()[0] in('DOF','SCF_CYCLES','RETURN_DISTANCE','GRADIENT_COMPLETE')}
    rows=[{k:float(v) for k,v in r.items()} for r in csv.DictReader((w/'md_steps.csv').read_text().splitlines())]
    return w,out,rows
drift=lambda rows:max(abs(r['drift_Eh']) for r in rows)

# H2 released from 0.9 A (0.15 Eh above its minimum), 20 fs with two time steps. Velocity Verlet is second order: half the step, a quarter of the energy error.
w,o,a=run('h2_dt005',H2,400,0.05); w2,o2,b=run('h2_dt01',H2,200,0.1)
assert o['DOF']=='1' and abs(a[0]['temperature_K']-300)<1e-9,(o,a[0])
ratio=drift(b)/drift(a)
assert drift(a)<5e-4 and 3.8<ratio<4.2,(drift(a),drift(b),ratio)
assert max(r['kinetic_Eh'] for r in a)>10*a[0]['kinetic_Eh'],'the bond did not move'
print(f'H2 NVE 20 fs: 3N-5 = 1 degree of freedom, T(0) = 300 K exactly, energy error {drift(a):.1e} Eh at 0.05 fs and {ratio:.2f} times that at 0.1 fs: PASS',flush=True)

# Time reversal: 50 steps, velocities flipped, 50 steps: back at the start
w,o,r=run('h2_reverse',H2,50,0.1,300,7,'reverse')
assert float(o['RETURN_DISTANCE'])<1e-7 and len(r)==101,o
print(f"H2 time reversal: returns to the initial geometry within {o['RETURN_DISTANCE']} bohr: PASS",flush=True)

# Water, 300 K, 20 fs: conservation, momenta stay zero, trajectory file
w,o,cold=run('water_cold',WATER,40,0.5,300,11)
assert o['DOF']=='3' and abs(cold[0]['temperature_K']-300)<1e-9,(o,cold[0])
assert drift(cold)<2e-4,drift(cold)   # the initial kinetic energy is 1.4e-3 Eh
assert max(r['linear_momentum_au'] for r in cold)<1e-7 and max(r['angular_momentum_au'] for r in cold)<1e-6,(max(r['linear_momentum_au'] for r in cold),max(r['angular_momentum_au'] for r in cold))
lines=(w/'md_trajectory.xyz').read_text().splitlines()
assert len(lines)==41*5 and lines[1].startswith('opt_cycle=0 scan_point=0 energy_Eh=') and 'time_fs=20' in lines[40*5+1] and ' T_K=' in lines[1],lines[:2]
print(f'Water NVE 20 fs at 0.5 fs: 3N-6 = 3 degrees of freedom, energy error {drift(cold):.1e} Eh, P and L stay zero, 41 XYZ frames with the header the GUI reads: PASS',flush=True)

# Warm start (contract revision 2): same trajectory, fewer SCF cycles
w,ow,warm=run('water_warm',WATER,40,0.5,300,11,'warm')
worst=max(abs(x['total_Eh']-y['total_Eh']) for x,y in zip(cold,warm))
assert worst<1e-7 and int(ow['SCF_CYCLES'])<int(o['SCF_CYCLES']),(worst,o,ow)
print(f"Warm start: total energy equal within {worst:.1e} Eh along the run, {ow['SCF_CYCLES']} SCF cycles instead of {o['SCF_CYCLES']}: PASS",flush=True)

# Velocities read from the input: nothing is projected, 3N degrees of freedom
w,o,r=run('water_vel',WATER,2,0.5,0,0,'vel=v.txt',files={'v.txt':'0 0 0\n0 1e-4 0\n0 0 0\n'})
k=0.5*1822.888486209*1.00794*1e-8
assert o['DOF']=='9' and abs(r[0]['kinetic_Eh']-k)<1e-12 and abs(r[0]['temperature_K']-2*k/(9*3.166811563e-6))<1e-6,(o,r[0],k)
print('Velocities from a file: kept as given, 3N = 9 degrees of freedom, kinetic energy and T as computed by hand: PASS',flush=True)

# A free atom fixes the unit of time: after 2 fs at 1e-4 bohr per atomic unit of time it has moved 1e-4*2*41.341373335 bohr
ATOM=('1\nH\nH 0 0 0\n','QUANTUM_HYDROGENS NONE\nBASIS ELECTRON REGRESSION-S\nGAS ELECTRON ALPHA 1\nGAS ELECTRON BETA 0\n','tests/mp2/integration/data/BASIS')
w,o,r=run('atom',ATOM,4,0.5,0,0,'vel=v.txt',files={'v.txt':'0 0 1e-4\n'})
z=float((w/'md_trajectory.xyz').read_text().splitlines()[-1].split()[3])
assert abs(z-1e-4*2*41.341373335*0.529177210903)<1e-9 and drift(r)<1e-9,(z,drift(r))
print(f'Free atom: moves v*t with t in atomic units of time ({z:.9f} A in 2 fs), energy constant: PASS',flush=True)

# A velocity file of the wrong length is refused; MP2 forces are not those of the MP2 energy and the run says so
w,out,r=run('water_badvel',WATER,1,0.5,0,0,'vel=v.txt',files={'v.txt':'0 0 0\n0 1e-4 0\n0 0\n'},expect_ok=False)
assert 'FAILURE velocities: 8 values for 3 atoms' in out,out
w,o,r=run('h2_mp2',H2,2,0.1,300,7,scf='REFERENCE R\nMP2 ON\nMP2_CONTACT NONE\n'+SCF)
assert o['GRADIENT_COMPLETE']=='0',o
w,o,r=run('h2_hf',H2,2,0.1,300,7)
assert o['GRADIENT_COMPLETE']=='1',o
print('Wrong-sized velocity file refused; a run with MP2 reports that its forces omit a term: PASS',flush=True)
