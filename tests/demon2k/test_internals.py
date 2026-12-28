#!/usr/bin/env python3
"""Gate demon2k-opt4: redundant internal coordinates (src/Internals.h) and model Hessian (src/ModelHessian.h),
equations A1-A13, A16-A23, B1-B9 and B12 of the optimisation sheet, linear bend and improper dihedral of docs/INVESTIGACION_internas.md.
Reference: deMon2k 6.3.5, VWN/STO-3G/GEN-X2, OPTIMIZATION REDUNDANT, PRINT OPT COORD (run 2026-11-16): primitives, eigenvalues of the
start Hessian (5 decimals) and number of optimisation cycles.  The geometries of H2O, NH3, C2H6 and H2CO are the Z-matrix orientation
deMon2k generates, so the atom numbers are the same in both programs.
Usage: test_internals.py [build dir with the batch objects]"""
import os,shutil,subprocess,sys,tempfile
from pathlib import Path
sys.dont_write_bytecode=True
sys.path.insert(0,str(Path(__file__).resolve().parent))
from demon_cluster import CLUSTER
ROOT=Path(__file__).resolve().parents[2]
STO=os.environ.get('AGAVE_BASIS') or str(ROOT.parents[1]/'Nagual/BASIS')   # STO-3G: deMon2k library
BUILD=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch').resolve()
WORK=Path(tempfile.mkdtemp(prefix='agave-internals-'))
objs=[str(o) for o in sorted(BUILD.glob('*.o')) if o.name!='main.o']
cmd=['g++','-std=gnu++11','-O2','-fopenmp','-DBATCH','-DAGAVE_OPENMP','-I',str(ROOT/'src'),str(ROOT/'tests/demon2k/internals_run.cpp')]+objs+['-llapacke','-llapack','-lblas','-o',str(WORK/'internals_run')]
for attempt in range(3):   # this machine's g++ crashes at random
    p=subprocess.run(cmd,text=True,capture_output=True)
    if p.returncode==0: break
assert p.returncode==0,p.stderr[-2000:]

H2O=[(8,0,0,0),(1,0,0,0.958616),(1,0.924750,0,-0.295530)]
NH3=[(7,0,0,0),(1,0,0,1.002994),(1,0.976226,0,-0.300796),(1,-0.381376,-0.898672,-0.300899)]
C2H6=[(6,0,0,0),(6,0,0,1.52),(1,1.019700,0,-0.39),(1,-0.989692,0.051956,1.97),(1,-0.510150,-0.883259,-0.39),(1,0.509551,-0.883259,1.93),
      (1,0.423556,0.933274,1.93),(1,-0.509551,0.883259,-0.43)]
H2CO=[(6,0,0,0),(8,0,0,1.25),(1,0.95,0,-0.55),(1,-0.93,0,-0.60)]
CO2=[(6,0,0,0),(8,0,0,1.20),(8,0,0,-1.12)]
HCN=[(1,0,0,-1.10),(6,0,0,0),(7,0,0,1.18)]
# deMon2k: stretches (A, B, angstrom), bends (A, vertex, C, degrees), dihedrals (A, B, C, D, degrees), eigenvalues of the start Hessian, cycles
DEMON={
 'H2O':([(2,1,0.959),(3,1,0.971)],[(3,1,2,107.7)],[],[0.31440,0.36010,0.36010],6),
 'NH3':([(2,1,1.003),(3,1,1.022),(4,1,1.022)],[(3,1,2,107.1),(4,1,2,107.1),(4,1,3,105.7)],[(4,1,2,3,113.0)],[0.19999,0.30692,0.30775,0.36010,0.36010,0.36010],7),
 'H2CO':([(2,1,1.250),(3,1,1.098),(4,1,1.107)],[(3,1,2,120.1),(4,1,2,122.8),(4,1,3,117.1)],[(4,1,2,3,180.0)],[0.04124,0.31731,0.33861,0.35002,0.36010,0.37027],7),
 'C2H6':([(2,1,1.520),(3,1,1.092),(4,2,1.088),(5,1,1.092),(6,2,1.099),(7,2,1.104),(8,1,1.107)],
         [(3,1,2,110.9),(4,2,1,114.4),(5,1,2,110.9),(6,2,1,111.9),(7,2,1,111.8),(8,1,2,112.9),(5,1,3,108.0),(8,1,3,106.9),(6,2,4,107.8),(7,2,4,98.9),(8,1,5,107.0),(7,2,6,111.3)],
         [(4,2,1,3,177.0),(5,1,2,3,120.0),(6,2,1,3,-60.0),(7,2,1,3,65.6),(8,1,2,3,-120.0),(4,2,1,5,-63.0),(4,2,1,8,57.0),(5,1,2,6,60.0),(5,1,2,7,-174.4),(6,2,1,8,180.0),(7,2,1,8,-54.4)],None,5)}
# The same Hessians with HESSIAN LINDH and HESSIAN BAKER
DEMON_MODEL={('NH3','lindh'):[0.10068,0.26794,0.27134,0.58937,0.58946,0.62147],('H2CO','lindh'):[0.01067,0.21397,0.32476,0.45641,0.46940,0.94694],
             ('NH3','baker'):[0.13643,0.20000,0.20000,0.50000,0.50000,0.50000],('H2CO','baker'):[0.10000,0.20000,0.20000,0.50000,0.50000,0.50000]}

count=[0]
def atoms(geometry,model='fischer',expect_ok=True):
    count[0]+=1; f=WORK/f'a{count[0]}.txt'; f.write_text(''.join(f'{z} {x!r} {y!r} {w!r}\n' for z,x,y,w in geometry))
    p=subprocess.run([str(WORK/'internals_run'),'atoms',str(f),model],text=True,capture_output=True)
    assert (p.returncode==0)==expect_ok,(p.stdout[-800:],p.stderr[-800:])
    return parse(p.stdout)
def parse(text,last=False):
    o={'PRIM':[]}
    for l in text.splitlines():
        k=l.split()
        if not k: continue
        if k[0]=='PRIM': o['PRIM'].append((k[1],tuple(map(int,k[2:-1])),float(k[-1])))
        elif k[0]=='COUNT':
            o['COUNT']=list(map(int,k[1:]))
            if last: o['PRIM']=o['PRIM'][-sum(o['COUNT']):]
        elif k[0] in('HESSIAN_EIGENVALUES','FORCE_CONSTANTS'): o[k[0]]=list(map(float,k[1:]))
        elif k[0]=='CYCLE': o.setdefault('CYCLE',[]).append(k[1:])
        else: o[k[0]]=' '.join(k[1:])
    return o
def same(kind,a,b):   # a stretch or a bend read from either end is the same primitive, and so is a dihedral
    return a==b or a==b[::-1]
def match(mine,theirs,tol):
    """Every primitive of AGAVE is in the list of deMon2k with the same value; returns those of deMon2k that are left."""
    left=list(theirs)
    for kind,at,value in mine:
        hit=[t for t in left if same(kind,at,tuple(t[:-1])) and abs(abs(value-t[-1]+180)%360-180 if kind=='DIHEDRAL' else value-t[-1])<tol]
        assert hit,(kind,at,value,left)
        left.remove(hit[0])
    return left
def healthy(name,o,nvar):
    assert int(o['NVAR'])==nvar,(name,o['NVAR'])
    assert float(o['WILSON_DEVIATION'])<1e-8 and float(o['WILSON_LARGEST'])>0.5,(name,o)
    assert float(o['GRADIENT_DEVIATION'])<1e-10 and float(o['GRADIENT_LARGEST'])>0.1,(name,o)
    assert float(o['HESSIAN_DEVIATION'])<1e-10,(name,o)
    # A linear bend about an axis fixed in space is not invariant to rotations and the step does not rotate the molecule:
    # with two of them displaced at once a second-order part of the target (1e-6 for this step) is left out.
    tol=1e-5 if o['COUNT'][2] else 1e-8
    assert o['STEP_CONVERGED']=='1' and float(o['STEP_DEVIATION'])<tol and float(o['STEP_SCALE'])==1.0,(name,o)
    assert o['LIMITED_CONVERGED']=='1' and float(o['LIMITED_SCALE'])<1 and float(o['LIMITED_RMS'])<0.004+1e-3 and float(o['LIMITED_DEVIATION'])<tol,(name,o)
    return (f"B within {o['WILSON_DEVIATION']} of central differences, gradient recovered within {o['GRADIENT_DEVIATION']}, "
            f"step and back within {o['STEP_DEVIATION']}, RMS limit obeyed (scale {o['LIMITED_SCALE']})")

# Number by number against deMon2k: the same primitives and the same Fischer start Hessian
for name,geometry in (('H2O',H2O),('NH3',NH3),('H2CO',H2CO),('C2H6',C2H6)):
    stretch,bend,dihedral,eig,cycles=DEMON[name]
    o=atoms(geometry)
    text=healthy(name,o,3*len(geometry)-6)
    assert not match([q for q in o['PRIM'] if q[0]=='STRETCH'],stretch,5.1e-4) and not match([q for q in o['PRIM'] if q[0]=='BEND'],bend,0.051),name
    extra=match([q for q in o['PRIM'] if q[0]=='DIHEDRAL'],dihedral,0.051)
    assert o['COUNT'][2]==0 and o['JOINED']=='0' and o['PRUNED']=='0',o
    if eig:
        dev=max(abs(a-b) for a,b in zip(o['HESSIAN_EIGENVALUES'],eig))
        assert not extra and len(eig)==len(o['HESSIAN_EIGENVALUES']) and dev<4e-5,(name,extra,dev)   # the two tables of covalent radii differ by up to 2e-4 angstrom, 4e-5 in a bend constant
        print(f"{name}: the {sum(o['COUNT'])} primitives of deMon2k, Fischer Hessian eigenvalues within {dev:.1e} of deMon2k; {text}: PASS",flush=True)
    else:   # deMon2k adds the two improper dihedrals of its own Z-matrix; its Hessian is then another matrix
        assert sorted(extra)==[(5,1,2,3,120.0),(8,1,2,3,-120.0)],extra
        print(f"{name}: {sum(o['COUNT'])} primitives, all in the list of deMon2k, which has two more (the Z-matrix dihedrals 5-1-2-3 and 8-1-2-3); {text}: PASS",flush=True)
for (name,model),eig in DEMON_MODEL.items():
    o=atoms({'NH3':NH3,'H2CO':H2CO}[name],model)
    dev=max(abs(a-b) for a,b in zip(o['HESSIAN_EIGENVALUES'],eig))
    assert len(eig)==len(o['HESSIAN_EIGENVALUES']) and dev<1e-5,(name,model,dev)
    print(f'{name}, {model} Hessian: eigenvalues within {dev:.1e} of deMon2k: PASS',flush=True)
o=atoms(H2O,'unity')
assert o['FORCE_CONSTANTS']==[1.0,1.0,1.0],o
print('H2O, unit Hessian: every force constant is 1: PASS',flush=True)

# Linear molecules: deMon2k adds a dummy atom and keeps 3 degrees of freedom; AGAVE uses two linear bends and has the 4
for name,geometry in (('CO2',CO2),('HCN',HCN)):
    o=atoms(geometry)
    text=healthy(name,o,4)
    assert o['COUNT']==[2,0,2,0] and all(abs(q[2]-180)<1e-9 for q in o['PRIM'] if q[0]=='LINEAR'),o
    k=o['FORCE_CONSTANTS']
    assert k[2]==k[3] and 0.089<k[2]<1,k   # the constant of a bend
    print(f'{name}: 2 stretches and 2 linear bends at 180 degrees, 4 active coordinates; {text}: PASS',flush=True)
# 172 degrees is already a linear pair (deMon2k drops the bend from 170); the derivative is exact away from 180 too
o=atoms([(1,0.15,0,-1.09),(6,0,0,0),(7,0,0,1.18)])
assert o['COUNT']==[2,0,2,0] and float(o['WILSON_DEVIATION'])<1e-8 and o['STEP_CONVERGED']=='1' and float(o['STEP_DEVIATION'])<1e-5,o
assert o['NVAR']=='3',o   # the second linear bend is here the rotation of the bent molecule and stays out of the active space
bent=sorted(q[2] for q in o['PRIM'] if q[0]=='LINEAR')
assert abs(bent[0]-180)<1e-6 and abs(bent[1]-187.8355)<1e-3,bent
print(f"HCN bent to 172 degrees: linear pair ({bent[0]:.1f} and {bent[1]:.1f} degrees), B within {o['WILSON_DEVIATION']} of central differences: PASS",flush=True)
# SF6 with every trans pair bent to about 175 degrees: six linear bends about fixed axes and still 3 N - 6 active coordinates
SF6=[(16,0,0,0),(9,1.56,0.07,0),(9,-1.56,0.07,0),(9,0,1.56,0.07),(9,0,-1.56,0.07),(9,0.07,0,1.56),(9,0.07,0,-1.56)]
o=atoms(SF6)
text=healthy('SF6',o,15)
assert o['COUNT'][2]==6,o
print(f'SF6 with the trans pairs at 175 degrees: 6 linear bends, 15 active coordinates (no rigid rotation among them); {text}: PASS',flush=True)
# 165 degrees is an ordinary bend
o=atoms([(1,0.285,0,-1.06),(6,0,0,0),(7,0,0,1.18)])
assert o['COUNT']==[2,1,0,0] and int(o['NVAR'])==3,o
print('HCN bent to 165 degrees: ordinary bend: PASS',flush=True)

# Three fragments: one stretch between the closest atoms of each pair that is joined
o=atoms(CLUSTER)
text=healthy('cluster',o,30)
assert o['JOINED']=='2' and o['COUNT'][0]==11,o
joins=sorted(q[2] for q in o['PRIM'] if q[0]=='STRETCH')[-2:]
assert 1.9<joins[0]<joins[1]<3.3,joins
print(f"CH3Cl + H2O + NH3: 2 stretches join the fragments ({joins[0]:.3f} and {joins[1]:.3f} angstrom; deMon2k joins through its Z-matrix with 2.456 and 3.220), "
      f"{sum(o['COUNT'])} primitives (deMon2k 48), 30 active coordinates as in deMon2k; {text}: PASS",flush=True)

# A12: seven Li atoms with 18 stretches (more than 2 N) are pruned and still span the 15 degrees of freedom
LI7=[(3,0,0,2.0),(3,0,0,-2.05),(3,2.0,0,0),(3,-1.95,0,0),(3,0,2.1,0),(3,0,-2.0,0),(3,0.05,0,0)]
o=atoms(LI7)
text=healthy('Li7',o,15)
assert int(o['PRUNED'])>0 and o['COUNT'][0]==15,o
print(f"Li7: 18 stretches pruned to 15, {o['PRUNED']} primitives removed in all, 15 active coordinates; {text}: PASS",flush=True)

# An icosahedron of 13 Li: the pruned set loses rank, the full set is used and the object says so
import math
PHI=(1+5**0.5)/2; ICO=[(0,a,b*PHI) for a in (1,-1) for b in (1,-1)]; ICO+=[(b,c,a) for a,b,c in ICO[:4]]+[(c,a,b) for a,b,c in ICO[:4]]
LI13=[(3,0.02,0.01,-0.03)]+[(3,a*2.9/math.sqrt(1+PHI*PHI)+0.03*math.sin(i),b*2.9/math.sqrt(1+PHI*PHI)+0.02*math.cos(2*i),c*2.9/math.sqrt(1+PHI*PHI)-0.025*math.sin(3*i+1)) for i,(a,b,c) in enumerate(ICO)]
o=atoms(LI13)
text=healthy('Li13',o,33)
assert o['PRUNE_UNDONE']=='1' and o['PRUNED']=='0',o
print(f"Li13: pruning undone ({sum(o['COUNT'])} primitives kept), 33 active coordinates; {text}: PASS",flush=True)

# What the set cannot describe is said, not hidden
ALLENE=[(6,0,0,0),(6,0,0,1.31),(6,0,0,-1.31),(1,0.93,0,1.87),(1,-0.93,0,1.87),(1,0,0.93,-1.87),(1,0,-0.93,-1.87)]
for name,geometry,why in (('allene (no dihedral across the linear C=C=C)',ALLENE,'rank_deficient: 14 active coordinates, 15 needed'),('one atom',[(8,0,0,0)],'needs_two_atoms_and_three_coordinates_each'),
                          ('two atoms at one point',[(8,0,0,0),(1,0,0,0)],'coincident_atoms'),('atomic number 130',[(8,0,0,0),(130,0,0,1)],'unknown_element')):
    o=atoms(geometry,expect_ok=False)
    assert o.get('FAILURE')==why,(name,o)
    print(f'{name}: reported as {why.split(":")[0]}: PASS',flush=True)

# B12
p=subprocess.run([str(WORK/'internals_run'),'bfgs'],text=True,capture_output=True)
o=parse(p.stdout)
assert p.returncode==0 and o['BFGS_CYCLES']=='6' and o['BFGS_UPDATES']=='6' and float(o['BFGS_HESSIAN_DEVIATION'])<1e-10 and float(o['BFGS_SECANT'])<1e-12 and o['BFGS_REFUSED']=='1',o
print(f"BFGS on a quadratic in 6 variables with exact line searches: the exact Hessian after 6 updates (within {o['BFGS_HESSIAN_DEVIATION']}); negative curvature and a null step refused: PASS",flush=True)

# Measure: Hartree-Fock/STO-3G minimisations with the Fischer Hessian, BFGS and a Newton step cut to 0.3 (driver), against deMon2k
# (another energy: VWN with fitted Coulomb) and against the Cartesian OPT of AGAVE with the same force thresholds.
JOB=('GEOMETRY XYZ mol.xyz\nQUANTUM_HYDROGENS NONE\nBASIS ELECTRON STO-3G\nGAS ELECTRON ALPHA {n}\nGAS ELECTRON BETA {n}\nSCF Hartree-Fock\nTOLERANCE 1e-10\n'
     'RESIDUAL_TOLERANCE 1e-8\nDENSITY_TOLERANCE 1e-8\nMAX_CYCLES 200\nOUTPUT result\n{extra}END\n')
SYMBOL={1:'H',6:'C',7:'N',8:'O',17:'Cl'}
def job(name,geometry,extra=''):
    w=WORK/name; w.mkdir(); shutil.copy(STO,w/'BASIS')
    (w/'mol.xyz').write_text(f'{len(geometry)}\n{name}\n'+''.join(f'{SYMBOL[z]} {x!r} {y!r} {v!r}\n' for z,x,y,v in geometry))
    (w/'job.inp').write_text(JOB.format(n=sum(a[0] for a in geometry)//2,extra=extra))
    return w,dict(os.environ,OMP_NUM_THREADS='1',AGAVE_BASIS=str(w/'BASIS'))
def internal(name,geometry):
    w,env=job(name,geometry)
    p=subprocess.run([str(WORK/'internals_run'),'opt','job.inp'],cwd=w,env=env,text=True,capture_output=True,timeout=3600)
    o=parse(p.stdout,last=True)
    assert p.returncode==0 and 'CONVERGED' in o,(name,p.stdout[-1500:],p.stderr[-800:])
    energies=[float(c[1]) for c in o['CYCLE']]
    assert energies[-1]<=min(energies)+1e-9,(name,energies)
    o['UPHILL']=sum(b>a+1e-7 for a,b in zip(energies,energies[1:]))   # the driver has no step rejection (gate 5)
    return int(o['CONVERGED']),float(o['ENERGY']),o
def cartesian(name,geometry):
    w,env=job(name+'_cartesian',geometry,'OPT ON\nOPT_MAX_CYCLES 200\nOPT_MAX_FORCE 4.5e-4\nOPT_RMS_FORCE 3.0e-4\nOPT_MAX_DISPLACEMENT 10\nOPT_RMS_DISPLACEMENT 10\n')
    p=subprocess.run([str(BUILD/'agave_batch'),'job.inp'],cwd=w,env=env,text=True,capture_output=True,timeout=3600)
    status=[l for l in p.stdout.splitlines() if l.startswith('OPT STATUS: CONVERGED')]
    assert p.returncode==0 and status,(name,p.stdout[-1500:])
    energy=[l for l in p.stdout.splitlines() if l.startswith('OPT: cycle=')][-1].split('E=')[1].split()[0]
    return int(status[0].split('cycles=')[1].split()[0]),float(energy)
for name,geometry,against in (('H2O',H2O,True),('NH3',NH3,True),('H2CO',H2CO,False),('C2H6',C2H6,False),('CO2',CO2,False),('HCN',HCN,False)):
    n,e,o=internal(name,geometry)
    demon={'CO2':8,'HCN':7}.get(name) or DEMON[name][4]
    assert n<=demon+2,(name,n,demon)
    line=f'{name}: converged in {n} cycles (deMon2k {demon})'
    if o['UPHILL']: line+=f", {o['UPHILL']} step uphill"
    if o['COUNT'][2]: assert all(abs(q[2]-180)<0.01 for q in o['PRIM'] if q[0]=='LINEAR'),o['PRIM']; line+=', still linear'
    if against:   # cartesiana de referencia: solo H2O y NH3, el resto es lento
        nc,ec=cartesian(name,geometry)
        assert abs(e-ec)<2e-5,(name,n,nc,e,ec)   # mismo minimo; los ciclos solo se informan
        line+=f'; Cartesian OPT {nc} cycles, same energy within {abs(e-ec):.1e} Eh'
    print(line+': PASS',flush=True)
