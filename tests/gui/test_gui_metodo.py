#!/usr/bin/env python3
"""MÉTODO fija las claves: cada control escribe la suya en el .inp, se restaura al abrirlo, y HF oculta lo de ADFT."""
import entorno   # config propia
import json,os,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
GUI=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-gui/agave').resolve()
if not GUI.exists(): print('SKIP: GUI binary not built:',GUI); sys.exit(0)
DATA=ROOT/'tests/mp2/multicomponent/data'
w=Path(tempfile.mkdtemp(prefix='agave-metodo-'))
for f in ('BASIS','water.xyz'): shutil.copy(DATA/f,w/f)
INP='''GEOMETRY XYZ water.xyz
BASIS ELECTRON MINIMAL-MC-MP2
QUANTUM_HYDROGENS NONE
GAS ELECTRON ALPHA 5
GAS ELECTRON BETA 5
SCF %s
REFERENCE %s
OUTPUT w
END
'''
def drive(steps):
    (w/'g.json').write_text(json.dumps([dict(do='resize',w=1366,h=768)]+steps))
    e=dict(os.environ,OMP_NUM_THREADS='1',QT_QPA_PLATFORM='offscreen',AGAVE_LANG='en',AGAVE_BASIS=str(w/'BASIS'),AGAVE_DRIVER=str(w/'g.json'))
    p=subprocess.run([str(GUI)],cwd=w,env=e,text=True,capture_output=True,timeout=300)
    assert p.returncode==0,(p.stdout+p.stderr)[-1500:]
def do(verb,target='',**k): return dict(do=verb,target=target,**k)
def st(target,value): return do('set',target,value=value)
def keys(name):   # clave -> texto; el bloque PROPAGATOR se aplana
    d={}
    for l in (w/name).read_text().splitlines():
        t=l.split('#')[0].split(None,1)
        if len(t)==2: d[t[0]]=t[1].strip()
    return d
def same(a,b):
    try: return all(abs(float(x)-float(y))<=1e-9*abs(float(x)) for x,y in zip(a.split(),b.split())) and len(a.split())==len(b.split())
    except ValueError: return a==b
def shown(name):   # objectName -> texto de lo visible fuera de Telemetry
    return {x['name']:x['text'] for x in json.load(open(w/name)) if x['name'] and x['shown'] and 'Telemetry' not in x['path']}
def trip(label,method,reference,steps,expect,absent=()):
    (w/'in.inp').write_text(INP%(method,reference))
    drive([do('open',file='in.inp')]+steps+[do('wait',ms=900),do('save',file='one.inp')])
    drive([do('open',file='one.inp'),do('wait',ms=900),do('save',file='two.inp')])
    one,two=keys('one.inp'),keys('two.inp')
    for k,v in expect.items():
        assert k in one and (k=='RT_FIELD' and v.split()[0]==one[k].split()[0] and same(v.split(None,1)[1],one[k].split(None,1)[1]) or same(v,one[k])),(label,k,v,one.get(k))
    for k in absent: assert k not in one,(label,k,one[k])
    for k,v in one.items():
        if k!='GEOMETRY': assert k in two and same(v,two[k]),(label,'reopened',k,v,two.get(k))
    print(f'{label}: {len(expect)} keys written and restored: PASS',flush=True)
def crit(values): return [st('Crit_'+k,'true' if v=='ON' else 'false' if v=='OFF' else v) for k,v in values.items()]

# A: SCF
CONV={'TOLERANCE':'2e-07','RESIDUAL_TOLERANCE':'3e-06','DENSITY_TOLERANCE':'0.05','FIT_TOLERANCE':'2e-06','MINMAX_TOLERANCE':'3e-07','MAX_CYCLES':'321',
 'MU_TOLERANCE':'1e-11','DIIS':'OFF','DIIS_START':'5','DIIS_SIZE':'6','DAMPING':'OFF','MIXING':'0.25','SCREENING_TOLERANCE':'1e-10'}
CERT={'SCF_STREAK':'3','ORTHONORMALITY_TOLERANCE':'1e-06','IDEMPOTENCY_TOLERANCE':'2e-06','SYMMETRY_TOLERANCE':'3e-08','PARTICLE_TOLERANCE':'2e-06',
 'SPIN_CONTAMINATION_TOLERANCE':'0.02','MATRIX_DIAGNOSTICS':'CYCLE','G_THRESHOLD':'1e-10','AUX_METRIC_THRESHOLD':'1e-09','SOLVER':'SVD','CERTIFY_SOLVER':'ON','AUX_BASIS':'GENERATED'}
theory=do('click','ScfTheory',modal='accept',modal_set={'TheoryGridRadial':'EULER-MACLAURIN','TheoryGrid':'99x590','TheoryReference':'No restringida (U)'})
trip('SCF ADFT + Mermin','Hartree-Fock','R',[st('ScfMethod','DFT / ADFT'),st('MerminYes','true'),st('MerminTemperature','1500'),st('MerminEnsemble','MACROCANON'),
 st('MerminConstraint','FIXED'),st('MerminMuAlpha','-0.25'),st('MerminMuBeta','-0.5')]+crit(CONV)+crit(CERT)+[theory],
 dict(CONV,**CERT,SCF='Dirac-VWN',MERMIN='ON',TEMPERATURE='1500',MERMIN_ENSEMBLE='MACROCANON',SPIN_CONSTRAINT='FIXED',CHEMICAL_POTENTIAL='-0.25 -0.5',
      GRID='99x590',GRID_RADIAL='EULER-MACLAURIN',REFERENCE='U'))
trip('SCF without Mermin','Hartree-Fock','R',crit({'PARTICLE_TOLERANCE':'2e-06','SPIN_CONTAMINATION_TOLERANCE':'0.02'}),
 {'PARTICLE_TOLERANCE':'2e-06','SPIN_CONTAMINATION_TOLERANCE':'0.02','MERMIN':'OFF'},('TEMPERATURE','MERMIN_ENSEMBLE'))

# B: OPT y MD
OPT={'OPT_METHOD':'PRFO','OPT_HESSIAN':'LINDH','OPT_UPDATE':'SR1','OPT_LINESEARCH':'ARMIJO','OPT_STEP':'0.04','OPT_FOLLOW':'2','SCAN_TS':'ON','OPT_MAX_CYCLES':'33',
 'OPT_MAX_FORCE':'0.0005','OPT_RMS_FORCE':'0.0002','OPT_MAX_DISPLACEMENT':'0.002','OPT_RMS_DISPLACEMENT':'0.001','OPT_TRUST_MAX':'0.3','OPT_TRUST_RMS':'0.15',
 'OPT_ARMIJO':'0.001','CONSTRAINT_TOLERANCE':'1e-06'}
trip('OPT','Hartree-Fock','R',crit(OPT),OPT)
trip('OPT by method','Hartree-Fock','R',crit({'OPT_HESSIAN':'LINDH','OPT_UPDATE':'SR1'})+crit({'OPT_HESSIAN':'AUTO','OPT_UPDATE':'AUTO'}),{},('OPT_HESSIAN','OPT_UPDATE'))
(w/'h2.xyz').write_text('2\nh2\nH 0 0 0\nH 0 0 0.9\n')
(w/'h2.inp').write_text((INP%('Hartree-Fock','R')).replace('water','h2').replace('ALPHA 5','ALPHA 1').replace('BETA 5','BETA 1'))
drive([do('open',file='h2.inp'),do('click','ScfGo'),do('waitfor','SCFStatus',contains='converged'),do('wait',ms=900)]+crit({'OPT_MAX_CYCLES':'1','OPT_METHOD':'RFO'})
 +[do('click','OptSetup'),do('click','OptStart'),do('wait',ms=4000),do('dump',file='opt.json')])
says=[x['text'] for x in json.load(open(w/'opt.json')) if x['name']=='OptStatus'][0]
assert 'maximum_cycles' in says,says
print('OPT run obeys the MÉTODO keys after Setup: PASS',flush=True)
MD={'MD':'ON','MD_STEPS':'12','MD_TIMESTEP':'0.4','MD_TEMPERATURE':'310','MD_SEED':'7','MD_WARM_START':'ON','MD_EQUILIBRATION':'2','MD_RDF':'O-H','MD_RDF_MAX':'8',
 'MD_RDF_WIDTH':'0.02','MD_THERMOSTAT':'NOSE_HOOVER','MD_NHC_LENGTH':'4','MD_NHC_FREQUENCY':'1400','DISPERSION':'D2','DISPERSION_S6':'0.75'}
DRIFT={'MD_DRIFT_WARNING':'2','MD_DRIFT_FAIL':'11','MD_DRIFT_MIN_STEPS':'10','MD_DRIFT_MIN_PS':'0.2'}
trip('MD','Hartree-Fock','R',[st('Md_'+k,v) for k,v in MD.items()]+crit(DRIFT),dict(MD,**DRIFT))

# C: RT-ADFT
RT={'RT_TIMESTEP_AS':'0.2','RT_STEPS':'25','RT_INNER_MAX':'40','RT_FOCK_TOLERANCE':'1e-09','RT_ENERGY_TOLERANCE':'2e-08'}
trip('RT gaussian field','Dirac-VWN','R',crit(RT)+[st('RtField','GAUSSIAN')]+[st('Rt'+k,v) for k,v in (('Ex','0.001'),('Ey','-0.002'),('Ez','0.003'),('Center','12'),('Sigma','3'),('Omega','0.2'))],
 dict(RT,RT_FIELD='GAUSSIAN 0.001 -0.002 0.003 12 3 0.2'))
trip('RT kick','Dirac-VWN','R',[st('RtField','KICK'),st('RtEz','0.0005')],{'RT_FIELD':'KICK 0 0 0.0005'},('RT_STEPS',))
trip('RT without field','Dirac-VWN','R',[st('RtField','KICK'),st('RtEz','0.0005'),st('RtField','NONE')],{},('RT_FIELD','RT_STEPS'))
drive([do('open',file='h2.inp'),st('ScfMethod','DFT / ADFT'),do('click','ScfGo'),do('waitfor','SCFStatus',contains='converged')]+crit({'RT_TIMESTEP_AS':'0.2','RT_STEPS':'3'})
 +[st('RtField','KICK'),st('RtEz','0.001'),do('click','RtSetup'),do('waitfor',target='RtReady',contains='Ready to propagate',timeout=180000),do('click','RtStart'),do('waitfor',target='RtReady',contains='Ready to propagate',timeout=180000),do('dump',file='rt.json')])
steps=[x['items'] for x in json.load(open(w/'rt.json')) if x['name']=='RTSteps'][0]
assert len(steps)==3 and '0.600' in steps[0],steps
print('RT run obeys the MÉTODO keys: PASS',flush=True)

# D: Post-SCF
MP2={'MP2_DENOMINATOR_ZERO':'1e-11','MP2_DENOMINATOR_WARNING':'0.002','MP2_AMPLITUDE_NONPERTURBATIVE':'0.9','MP2_AMPLITUDE_WARNING':'0.6','MP2_SECTOR_SUM_TOLERANCE':'1e-09',
 'MP2_COUNTING_TOLERANCE':'1e-11','MP2_SPIN_TOLERANCE':'1e-05','MP2_CONTACT_TOLERANCE':'2e-05','MP2_MEMORY_MB':'256','MP2_AMPLITUDE_EXPORT':'0.01','MP2_MAXIMUM_EXPORT_ROWS':'500'}
ANG={'ANGULAR_LMAX':'0','ANGULAR_GRID_TOL':'2e-05','ANGULAR_DEGENERACY_TOL':'0','ANGULAR_CLUSTER_TOL':'0.01','ANGULAR_CLUSTER_MESH':'0.1'}
PROP={'POLE_TOL':'2e-08','HERMITICITY_TOL':'2e-12','SUM_RULE_ABS_TOL':'2e-10','SUM_RULE_REL_TOL':'2e-08','SPIN_CONTAMINATION_MAX':'2e-06','RESIDUE_CUTOFF':'0',
 'METRIC_THRESHOLD':'2e-08','ETA_SHIFT_TOL':'0.0002','ACTIVE_SPACE_SHIFT_TOL':'0.002'}
trip('MP2 on','Hartree-Fock','U',[st('text:MP2 NO','true')]+crit(MP2)+crit({'MP2_AMPLITUDE_WARNING':'0.95','MP2_DENOMINATOR_ZERO':'1'}),dict(MP2,MP2='ON',REFERENCE='U'))   # la pareja invertida se rechaza
trip('MP2 off','Hartree-Fock','R',crit(MP2),dict(MP2,MP2='OFF'))
trip('Angular','Hartree-Fock','R',crit(ANG)+crit({'ANGULAR_LMAX':'5'}),ANG)
trip('Propagator','Hartree-Fock','R',crit(PROP)+crit({'POLE_TOL':'-1'}),PROP)

ADFT=['Crit_'+k for k in ('FIT_TOLERANCE','MINMAX_TOLERANCE','G_THRESHOLD','AUX_METRIC_THRESHOLD','SOLVER','CERTIFY_SOLVER','AUX_BASIS')]
(w/'in.inp').write_text(INP%('Hartree-Fock','R'))
both=[do('click','ScfConvergence'),do('click','ScfCertification')]
drive([do('open',file='in.inp')]+both+[do('dump',file='hf.json'),st('ScfMethod','DFT / ADFT'),st('MerminYes','true'),do('wait',ms=300),do('dump',file='adft.json')])
hf,ad=shown('hf.json'),shown('adft.json')
assert 'Crit_TOLERANCE' in hf and 'Crit_SCF_STREAK' in hf and not [k for k in ADFT+['Crit_MU_TOLERANCE','MerminTemperature'] if k in hf],hf.keys()
assert not [k for k in ADFT+['Crit_MU_TOLERANCE','MerminTemperature'] if k not in ad] and 'MerminMuAlpha' not in ad,ad.keys()
print('HF hides G, auxiliary basis and ADFT criteria; Mermin fields only when on: PASS',flush=True)
# E: regresiones
base=INP%('Hartree-Fock','R')
def reopen(text,steps=()):
    (w/'in.inp').write_text(text)
    drive([do('open',file='in.inp'),*steps,do('wait',ms=900),do('save',file='one.inp')])
    return keys('one.inp')
k=reopen(base,crit({'SCREENING':'OFF'})+crit({'SCREENING_TOLERANCE':'1e-10'})); assert k.get('SCREENING')=='OFF',k
k=reopen(base.replace('OUTPUT','SCREENING OFF\nOUTPUT')); assert k.get('SCREENING')=='OFF',k
print('SCREENING OFF survives editing and reopening: PASS',flush=True)
k=reopen(base,crit({'RT_STEPS':'25'})+[do('click','Restore_RT_STEPS')]); assert 'RT_STEPS' not in k and k.get('RTADFT')!='ON',k
print('restoring RT_STEPS leaves RT off: PASS',flush=True)
for ref in ('R','ROKS','U'):
    k=reopen(INP%('Hartree-Fock',ref),[st('text:MP2 NO','true')]); assert k.get('REFERENCE')==ref,(ref,k)
    k=reopen(INP%('Hartree-Fock',ref),[st('text:MP2 NO','true'),st('text:MP2 SÍ','false')]); assert k.get('REFERENCE')==ref,(ref,k)
print('MP2 keeps the reference chosen in Theory: PASS',flush=True)
(w/'a.inp').write_text(base.replace('OUTPUT','MP2 ON\nMP2_DENOMINATOR_ZERO 1e-4\nMP2_DENOMINATOR_WARNING 2e-3\nOUTPUT'))
k=reopen(base.replace('OUTPUT','MP2_DENOMINATOR_WARNING 1e-5\nOUTPUT'),[do('open',file='a.inp'),do('open',file='in.inp')])
assert k.get('MP2_DENOMINATOR_WARNING')=='1e-5' and k.get('MP2')!='ON',k
k=reopen(base.replace('REFERENCE R\n',''),[do('open',file='a.inp'),do('open',file='in.inp')]); assert k.get('MP2')!='ON' and k.get('REFERENCE','AUTO')=='AUTO',k
print('opening an .inp does not inherit MP2 from the previous one: PASS',flush=True)
shutil.rmtree(w)
print('PASS metodo')
