#!/usr/bin/env python3
"""Properties P2: Fock space, route graph, certification/poles tables and the eta / active-space scans."""
import csv,os,re,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
EXE=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch/agave_batch').resolve()
MC=ROOT/'tests/mp2/multicomponent/data'
BASE=(ROOT/'tests/propagator/data/h2o_h3o_propagator.inp').read_text()
BASE=re.sub(r'(?m)^  CI_LEVEL .*','  CI_LEVEL PROTON_CI',BASE)
BASE=re.sub(r'(?m)^  PROCESS .*','  PROCESS BOTH',BASE)
def run(name,edit,**env):
    w=Path(tempfile.mkdtemp(prefix='agave-prop-'+name+'-'))
    for f in ('BASIS','oxygen.xyz'): shutil.copy(MC/f,w/f)
    (w/'job.inp').write_text(edit(BASE).replace('OUTPUT h2o_h3o_propagator','OUTPUT job'))
    p=subprocess.run([str(EXE),'job.inp'],cwd=w,env=dict(os.environ,OMP_NUM_THREADS='1',AGAVE_BASIS=str(w/'BASIS'),**env),text=True,capture_output=True,timeout=900)
    assert p.returncode==0,p.stderr
    (w/'stdout.log').write_text(p.stdout)
    return w
def table(w,name): return list(csv.DictReader((w/f'job_propagator_{name}.csv').read_text().splitlines()))
scans=lambda t:t.replace('  PRINT_SPIN_ANALYSIS','  ETA_SCAN YES\n  ACTIVE_SPACE_SCAN YES\n  PRINT_SPIN_ANALYSIS')
w=run('auto',scans)

# Fock space: every Ms of each N from all-alpha to all-beta, kets with 2 slots per orbital, spin-pure multiplets
fock=table(w,'fock')
sectors=[]
for r in fock:
    k=(int(r['n_protons']),int(r['n_alpha']),int(r['n_beta']))
    if k not in sectors: sectors.append(k)
assert sectors==[(1,1,0),(1,0,1),(2,2,0),(2,1,1),(2,0,2),(3,3,0),(3,2,1),(3,1,2),(3,0,3)],sectors
assert all(len(r['ket'])==8 for r in fock if r['ket'])           # |  6 slots  >
assert [r['ket'] for r in fock if (r['n_alpha'],r['n_beta'])==('2','0')][0]=='|↑0↑000⟩'
for r in fock:
    assert abs(int(r['two_ms']))<=int(r['two_s']),r                # |Ms| <= S
for c in {(r['n_alpha'],r['n_beta'],r['csf']) for r in fock if r['multiplet']}:
    norm=sum(float(r['coefficient'])**2 for r in fock if (r['n_alpha'],r['n_beta'],r['csf'])==c)
    assert abs(norm-1)<1e-9,(c,norm)
# interleaved ket order: the Ms=0 singlet of two protons in orbitals 1 and 2 is a minus combination, the triplet a plus one
sing={r['ket']:float(r['coefficient']) for r in fock if (r['n_alpha'],r['n_beta'],r['multiplet'],r['csf'])==('1','1','SINGLET','0')}
trip={r['ket']:float(r['coefficient']) for r in fock if (r['n_alpha'],r['n_beta'],r['multiplet'],r['csf'])==('1','1','TRIPLET','1')}
assert abs(sing['|↑00↓00⟩']+sing['|0↓↑000⟩'])<1e-9 and abs(trip['|↑00↓00⟩']-trip['|0↓↑000⟩'])<1e-9,(sing,trip)
assert all(abs(float(r['coefficient']))>1e-14 for r in fock if r['multiplet'])
print('Fock space sectors, kets and normalised multiplets: PASS',flush=True)

# routes: AUTO selects every admissible final multiplet; opposite-Ms partners are named
routes=table(w,'routes')
assert all(r['selected']=='1' for r in routes if r['status']=='READY') and {r['route'] for r in routes}>={'R1','R2','R3','R4'}
assert [r['final_two_s'] for r in routes if r['route']=='R4']==['1','3']
print('Routes AUTO: PASS',flush=True)

# certification / poles / scans
cert=table(w,'certification')
assert cert and all(r['residue_positive']=='1' and r['metric_ok']=='1' for r in cert)
poles=table(w,'poles'); assert poles and all(r['active_space']=='3' for r in poles)
eta=table(w,'eta'); assert [r['status'] for r in eta]==['PASS']*3,eta
act=table(w,'active_space'); assert act[0]['step_shift_eV']=='' and act[-1]['step_shift_eV']==act[-2]['max_pole_shift_eV'],act   # Gate U3b-3b: shift against the next smaller space
assert act[-1]['status']=='REFERENCE' and act[-1]['max_pole_shift_eV']=='0' and any(r['status']=='FAIL' for r in act)
print('Certification, poles, eta scan, active-space scan: PASS',flush=True)

# Gate U3b-3d-1: batch names every stage as it starts; a cancelled run says CANCELLED (not FAILED) and
# leaves no result table, only the log and the plan tables
stages=re.findall(r'(?m)^PROPAGATOR STAGE: (.+)$',(w/'stdout.log').read_text())
kinds=[s.split()[0] for s in stages]
assert kinds[0]=='MODEL' and kinds.count('SUM_RULES')==1 and kinds.count('ETA_SCAN')==1,stages
assert kinds.index('FCI_SECTOR')<kinds.index('SUM_RULES')<kinds.index('ETA_SCAN')<kinds.index('ACTIVE_SPACE'),stages
assert [s for s in stages if s.startswith('ACTIVE_SPACE')]==['ACTIVE_SPACE '+r['n_active_p'] for r in act[:-1]],stages
assert len(set(stages))==len(stages),stages
for at in ('MODEL','FCI_SECTOR','SUM_RULES','ETA_SCAN','ACTIVE_SPACE'):
    wc=run('cancel',scans,AGAVE_PROPAGATOR_CANCEL_AT=at)
    out=(wc/'stdout.log').read_text()
    assert 'PROPAGATOR POSTPROCESS: CANCELLED\n' in out and 'FAILED' not in out,(at,out[-800:])
    assert re.findall(r'(?m)^PROPAGATOR STAGE: (\w+)',out)[-1]==at,at
    for t in ('certification','poles','spectrum','eta','active_space'): assert not (wc/f'job_propagator_{t}.csv').exists(),(at,t)
    assert not (wc/'job_propagator_summary.txt').exists() and (wc/'job_propagator_fock.csv').exists(),at
    assert 'status CANCELLED' in (wc/'job_propagator_run.log').read_text(),at
    assert [r['certification'] for r in csv.DictReader((wc/'job_proton_affinity.csv').read_text().splitlines()) if r['method']=='G1PP']==['NOT RUN'],at
# the graded row: FAIL above the tolerance, PASS only with a shift within it
g=act[-2]
assert g['status'] in ('PASS','FAIL','NOT_EVALUATED') and (g['status']=='FAIL')==(g['max_pole_shift_eV']!='' and float(g['max_pole_shift_eV'])>float(g['tol_eV'])),g
print('Propagator stages, cancellation at every stage, graded row: PASS',flush=True)

# eta only broadens: a different ETA gives the same poles
w2=run('eta',lambda t:re.sub(r'(?m)^  ETA .*','  ETA 0.3',t))
assert (w2/'job_propagator_poles.csv').read_text()==(w/'job_propagator_poles.csv').read_text()
print('Poles independent of ETA: PASS',flush=True)

# manual selection: one BETA addition to the triplet, only the DOUBLET final multiplet
def manual(t):
    t=t.replace('ROUTE_MODE                AUTO','ROUTE_MODE MANUAL')
    return t.replace('OUTPUT h2o','PROPAGATOR_ROUTE {\n  ID PICK\n  INITIAL_STATE H2O_T1_M1\n  PROCESS ADDITION\n  PARTICLE_SPIN BETA\n  FINAL_MULTIPLET DOUBLET\n}\nOUTPUT h2o')
w3=run('manual',manual)
rt=table(w3,'routes')
assert [(r['final_two_s'],r['selected'],r['status']) for r in rt]==[('1','1','READY'),('3','0','NOT_SELECTED')],rt
print('Manual route: selected and NOT_SELECTED rows: PASS')

# Gate P3: the unified proton affinity table reads the dominant pole of every route and its certification
aff=list(csv.DictReader((w/'job_proton_affinity.csv').read_text().splitlines()))
g=[r for r in aff if r['method']=='G1PP']
cert={r['route']:r['status'] for r in table(w,'certification')}
assert {r['orbital_or_route'] for r in g}==set(cert),(g,cert)
for r in g:
    top=max((p for p in table(w,'poles') if p['route']==r['orbital_or_route']),key=lambda p:float(p['residue']))
    assert abs(float(r['energy_Eh'])+float(top['energy_hartree']))<1e-9
    run=re.search(r'CERTIFICATION: (\w+)',(w/'job_propagator_summary.txt').read_text()).group(1)
    worst='Failed' if 'Failed' in (run,cert[r['orbital_or_route']]) else ('Warning' if 'Warning' in (run,cert[r['orbital_or_route']]) else 'Certified')
    assert r['certification']=={'Certified':'CERTIFIED','Warning':'PARTIAL'}.get(worst,'NOT CERTIFIED'),(r,run)   # the run status caps the route
print('proton affinity G1PP rows: dominant pole and route certification: PASS')

# A failed rerun in the same directory leaves no result of the earlier run (also not in the affinity table)
bad=BASE.replace('OUTPUT h2o_h3o_propagator','OUTPUT job')
bad=re.sub(r'(?m)^(\s*INITIAL_PARTICLES\s+)\d+',r'\g<1>4',bad)
assert bad!=BASE.replace('OUTPUT h2o_h3o_propagator','OUTPUT job')
(w/'job.inp').write_text(bad)
p=subprocess.run([str(EXE),'job.inp'],cwd=w,env=dict(os.environ,OMP_NUM_THREADS='1',AGAVE_BASIS=str(w/'BASIS')),text=True,capture_output=True,timeout=900)
assert 'NOT RUN: reference has' in p.stdout,p.stdout[-800:]
for t in ('certification','poles','spectrum','eta','active_space'): assert not (w/f'job_propagator_{t}.csv').exists(),t
aff=list(csv.DictReader((w/'job_proton_affinity.csv').read_text().splitlines()))
assert [r['certification'] for r in aff if r['method']=='G1PP']==['NOT RUN']
print('failed propagator rerun: stale results removed, G1PP NOT RUN: PASS')
