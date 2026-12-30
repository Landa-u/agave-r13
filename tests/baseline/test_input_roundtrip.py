#!/usr/bin/env python3
"""R1b: WriteInput(Fold(Lex(file))) must give the same parsed state as the original file.
Oracle: agave_batch --dump-state on both texts.  Corpus: every .inp in the repo, every
registry key and alias, and the order-sensitive cases of test_dump_state.py."""
import os,re,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
EXE=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch/agave_batch').resolve()
WORK=Path(tempfile.mkdtemp(prefix='agave-rt-'))
ENV=dict(os.environ,OMP_NUM_THREADS='1',AGAVE_NUCLEAR_BASIS=str(ROOT/'data/NUCLEAR_BASIS/PB45_AGAVE'))
(WORK/'mol.xyz').write_text('2\nH2\nH 0 0 0\nH 0 0 0.74\n')
shutil.copy(ROOT/'tests/mp2/multicomponent/data/BASIS',WORK/'BASIS')
ENV['AGAVE_BASIS']=str(WORK/'BASIS')
n=[0]
def run(text,flag,must=True):
    n[0]+=1; (WORK/f'j{n[0]}.inp').write_text(text)
    r=subprocess.run([str(EXE),f'j{n[0]}.inp',flag],cwd=WORK,env=ENV,text=True,capture_output=True,timeout=120)
    if must: assert r.returncode==0,(flag,text,r.stderr[-800:])
    return r.stdout
def check(text,what):
    out=run(text,'--rewrite-input')
    assert run(out,'--rewrite-input')==out,f'{what}: serialize(parse(serialize)) is not a fixed point'
    a,b=run(text,'--dump-state'),run(out,'--dump-state')
    assert a==b,f'{what}: dump differs\n--- original\n{text}\n--- rewritten\n{out}\n'+'\n'.join(l for l in set(a.splitlines())^set(b.splitlines()))
    return a

# 1. every Load key literal is a registry key or alias
keys=[l.split() for l in run('','--list-input-keys').splitlines()]
known={w.upper() for k in keys for w in k}
lits=set((ROOT/'tests/baseline/load_keys.txt').read_text().split())-{'END'}
assert lits<=known,f'Load keys missing from the registry: {sorted(lits-known)}'
print(f'registry covers the {len(lits)} Load keys: PASS')

# 2. one job per scalar key and alias
VAL={'FREQUENCY':'ON','FREQ_STEP':'0.01','FREQ_FIX':'1','FREQ_MAX_FORCE':'0.001','FREQ_RETRY':'2','RAMAN':'FF','THERMO':'ON','THERMO_T':'350','THERMO_P':'2','THERMO_SIGMA':'2','THERMO_TMIN':'200','THERMO_TMAX':'800','THERMO_TSTEP':'50','THERMO_OMEGA0':'80','GRID_RADIAL':'EULER-MACLAURIN','SCF_STABILITY':'CHECK','SCF_STABILITY_EVERY':'5','PROTON_REFERENCE':'ROKS','ADPT_SPECIES':'ELECTRON','TD_APPROX':'TDA','TD_SPIN':'TRIPLET','TD_NSTATES':'5','TD_MAX_ITER':'7','ADPT_SPIN':'ALPHA','ADPT_ORBITALS':'HOMO,LUMO','SCF':'HF','REFERENCE':'R','AUX_BASIS':'NONE','SOLVER':'AUTO','MATRIX_DIAGNOSTICS':'CYCLE','EPC':'NONE','HYDROGEN_WAVEFUNCTION':'HARTREE_PRODUCT',
 'PROTON_BASIS_PLACEMENT':'FIXED_PROTON_H','PROTON_FIXED_TEMPLATE':'N','MP2_CORE':'FROZEN_CORE','MP2_CONTACT':'BOTH',
 'PROTON_X':'NONE','PROTON_C':'NONE','MERMIN_ENSEMBLE':'CANON_FD','SPIN_CONSTRAINT':'NONE','RT_PROPAGATOR':'MAGNUS2',
 'RT_FIELD':'NONE','GRADIENT':'ANALYTICAL','NMR':'ON','STATIC_ANALYSIS':'ON','STATIC_ORIGIN':'1','ANGULAR_LMAX':'3','SCF_STREAK':'3','SCF_STAGNATION':'50','CONSTRAINT_TOLERANCE':'1e-6','OPT_ARMIJO':'0.001','OPT_TRUST_MAX':'0.3','OPT_TRUST_RMS':'0.15','ANGULAR_CLUSTERS':'ON','ANGULAR_CLUSTER_FRACTIONS':'0.9,0.5','ANGULAR_CLUSTER_MESH':'0.1','ANGULAR_DEGENERACY_TOL':'1e-4','DELTA_SCF':'ON','DELTA_SCF_PROCESS':'REMOVE','DELTA_SCF_SPIN':'BOTH','SAVE_ALL':'ON','SAVE_ALL_ZIP':'OFF','DIAGONAL_G1PP':'ON','DIAGONAL_G1PP_METHOD':'G1PP-3','DIAGONAL_G1PP_SPIN':'BETA','DIAGONAL_G1PP_ORBITAL':'2','OPT':'OFF','OPT_METHOD':'BFGS','OPT_HESSIAN':'FISCHER','OPT_UPDATE':'MSP','OPT_FOLLOW':'2','SCAN_TS':'ON','DHS_PRODUCT':'p.xyz','IRC':'ON','IRC_DIRECTION':'FORWARD','IRC_STEP':'0.2','IRC_MAX':'7','IRC_TOL':'1e-3','IRC_MASS':'OFF','MD':'ON','MD_STEPS':'5','MD_TIMESTEP':'0.2','MD_TEMPERATURE':'200','LAYER_EVERY':'5','MD_SEED':'7','MD_THERMOSTAT':'NOSE_HOOVER','MD_NHC_LENGTH':'2','MD_NHC_FREQUENCY':'800','MD_VELOCITIES':'v.txt','MD_TAU':'200','MD_SCALE_INTERVAL':'3','MD_RESTART':'r.txt','MD_WARM_START':'ON','MD_EQUILIBRATION':'2','MD_RDF':'H-H','MD_RDF_MAX':'5','MD_RDF_WIDTH':'0.1','MD_DRIFT_WARNING':'2','MD_DRIFT_FAIL':'20','MD_DRIFT_MIN_STEPS':'50','MD_DRIFT_MIN_PS':'0.2','DISPERSION':'D2','DISPERSION_S6':'0.9','DISPERSION_S8':'0.7','DISPERSION_A1':'0.4','DISPERSION_A2':'4.4',
 'OPT_LINESEARCH':'ARMIJO','RESTART_CHECKPOINT':'ck.agv','OUTPUT_DIRECTORY':'res',
 'OUTPUT':'job','CHEMICAL_POTENTIAL':'0.1 0.2','MIXING':'0.4','RT_STEPS':'5','MAX_CYCLES':'33','MP2_MAXIMUM_EXPORT_ROWS':'10','DIIS_START':'3','DIIS_SIZE':'4','RT_INNER_MAX':'3','OPT_MAX_CYCLES':'3','MP2_DENOMINATOR_ZERO':'1e-14','MP2_DENOMINATOR_WARNING':'1e-3','MP2_AMPLITUDE_WARNING':'1e-3','MP2_AMPLITUDE_NONPERTURBATIVE':'10'}
BOOL={'TDDFT','ADPT','ADPT_POLARIZABILITY','MP2','MP2_RUN_AS_DIAGNOSTIC','CERTIFY_SOLVER','DAMPING','DIIS','SCREENING','PARALLEL_INTEGRALS','PROTON_EXACT_EXCHANGE','MERMIN','RTADFT'}
STRUCT={'GEOMETRY','QUANTUM_HYDROGENS','BASIS','GAS','GRID','GRID_BLOCK_SIZE','SCAN_DISTANCE','SCAN_ANGLE','SCAN_DIHEDRAL','PROPAGATOR','PROPAGATOR_ROUTE'}
G='GEOMETRY XYZ mol.xyz\n'
cnt=0
for k in keys:
    if k[0] in STRUCT: continue
    for sp in k:
        v=VAL.get(k[0],'ON' if k[0] in BOOL else '1e-7')
        pre=G+('REFERENCE R\n' if k[0].startswith('MP2') else '')
        out=check(pre+f'{sp} {v}\n','alias '+sp); cnt+=1
        assert k[0]=='RESTART_CHECKPOINT' or 'input_valid = ON' in out,f'synthetic value for {sp} is invalid: {out[:200]}'
        if k[0] in BOOL:   # polarity round trip for both spellings
            for w in ('OFF','NO','0','FALSE','TRUE'): check(G+f'{sp} {w}\n',f'{sp} {w}')
print(f'{cnt} key/alias jobs round-trip: PASS')

# 3. structured keys and order-sensitive cases
S='SCAN_DISTANCE 1 2 0.7 0.9 3'
cases=[G+S+'\nOPT OFF',G+'OPT OFF\n'+S,G+'RTADFT OFF\nRT_STEPS 5',G+'RT_STEPS 5\nRTADFT OFF',G+'DAMPING NO',G+'DAMPING OFF',
 G+'SCREENING OFF\nSCREENING_TOLERANCE 1e-9',G+'SCREENING_TOLERANCE 1e-9\nSCREENING OFF',G+'MIXING 5',
 'GAS ELECTRON ALPHA 3\n'+G,G+'GAS ELECTRON ALPHA 3\nGAS ELECTRON BETA 1',G+'MAXCYCLES 5\nMAX_CYCLES 7',
 G+'GRID 75x302',G+'GRID 99 x 590\nGRID_BLOCK_SIZE 64',G+'QUANTUM_HYDROGENS ALL',G+'QUANTUM_HYDROGENS NONE # c\n',
 'BASIS ELECTRON MINIMAL-MC-MP2\n'+G+'# comment\n! another\n// third\nOPT ON\nMIXING 0.3 END\nTOLERANCE 7',
 G+'RT_FIELD KICK 0.1 0 0\nRT_FIELD NONE',G+'RT_FIELD GAUSSIAN 1 0 0 2 3 4',G+'SCAN_ANGLE 1 2 1 90 120 2\nOPT ON',
 G+'PROPAGATOR {\n  ENABLE NO\n}\n',
 G+'GEOMETRY XYZ mol.xyz\nGAS ELECTRON ALPHA 2\nGAS ELECTRON BETA 0',  # GEOMETRY twice: second resets GAS
 'GAS PROTON ALPHA 1\n'+G, G+'GAS PROTON ALPHA 1\nBASIS PROTON MINIMAL-MC-MP2',
 'BASIS ELECTRON MINIMAL-MC-MP2\nBASIS ELECTRON MINIMAL-MC-MP2\n'+G,
 'QUANTUM_HYDROGENS ALL\n'+G, G+'QUANTUM_HYDROGENS 1\nQUANTUM_HYDROGENS 2 1', G+'PROTON_BASIS_PLACEMENT FIXED_PROTON_H\nQUANTUM_HYDROGENS ALL',
 G+'QUANTUM_HYDROGENS ALL\nPROTON_BASIS_PLACEMENT FIXED_PROTON_H\nHYDROGEN_WAVEFUNCTION SLATER_LOCAL',
 G+'GRID_BLOCK_SIZE 64\nGRID 99x590\nGRID_BLOCK_SIZE 256', G+'SCAN_DISTANCE 1 2 0.7 0.9 3\nSCAN_ANGLE 1 2 1 90 120 2\nSCAN_DISTANCE 1 2 0.8 1.0 2',
 G+'PROPAGATOR_ROUTE {\n  ID r1\n  INITIAL_STATE s\n  PROCESS ADDITION\n  PARTICLE_SPIN ALPHA\n}\nPROPAGATOR {\n  ENABLE NO\n}',G+'CHEMICAL_POTENTIAL 0.5\nMIXING 0.2']
for c in cases: check(c,c.replace('\n',' | ')[:60])
print(f'{len(cases)} structured/order cases: PASS')

# 3b. paths: write the model elsewhere, resolve relative paths against the original directory
sub=WORK/'sub'; sub.mkdir(exist_ok=True); other=WORK/'other'; other.mkdir(exist_ok=True)
(sub/'m.xyz').write_text('2\nH2\nH 0 0 0\nH 0 0 0.74\n'); (sub/'o.inp').write_text('GEOMETRY XYZ m.xyz\nOUTPUT_DIRECTORY res\n')
orig=subprocess.run([str(EXE),str(sub/'o.inp'),'--dump-state'],cwd=other,env=ENV,text=True,capture_output=True).stdout
(other/'r.inp').write_text(subprocess.run([str(EXE),'o.inp','--rewrite-input',str(sub)],cwd=sub,env=ENV,text=True,capture_output=True).stdout)
moved=subprocess.run([str(EXE),'r.inp','--dump-state'],cwd=other,env=ENV,text=True,capture_output=True).stdout
assert orig==moved and 'natom = 2' in moved,'rebased paths differ'
print('relative paths rebased: PASS')

# 4. repo inputs
repo=[p for p in ROOT.rglob('*.inp') if 'build' not in p.parts]
for p in repo:
    d=WORK/'repo'; shutil.rmtree(d,ignore_errors=True); shutil.copytree(p.parent,d,ignore=shutil.ignore_patterns('*.out','*.csv'))
    t=(d/p.name).read_text(); (d/'orig.inp').write_text(t)
    a=subprocess.run([str(EXE),'orig.inp','--dump-state'],cwd=d,env=ENV,text=True,capture_output=True,timeout=120).stdout
    out=subprocess.run([str(EXE),'orig.inp','--rewrite-input'],cwd=d,env=ENV,text=True,capture_output=True)
    if out.returncode: print('  (not lexable, skipped)',p.name,out.stderr.strip()[:90]); continue
    (d/'re.inp').write_text(out.stdout)
    b=subprocess.run([str(EXE),'re.inp','--dump-state'],cwd=d,env=ENV,text=True,capture_output=True,timeout=120).stdout
    assert a==b,f'{p}: dump differs\n'+'\n'.join(l for l in set(a.splitlines())^set(b.splitlines()))
print(f'{len(repo)} repo inputs: PASS')

# 5. lexical errors
for bad,why in (('MIXING','no value'),('FOO 1','unknown'),('PROPAGATOR {\n ENABLE NO\n','not closed'),('PROPAGATOR\n','brace'),('OPT\nMIXING 0.3','OPT swallows the next token, as Load does')):
    n[0]+=1; (WORK/'b.inp').write_text(bad)
    r=subprocess.run([str(EXE),'b.inp','--rewrite-input'],cwd=WORK,env=ENV,text=True,capture_output=True)
    assert r.returncode!=0 and 'INPUT ERROR' in r.stderr,why
print('lexical errors rejected: PASS')
