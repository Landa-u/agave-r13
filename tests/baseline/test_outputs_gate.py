#!/usr/bin/env python3
"""Properties P2: Fock space, route graph, certification/poles tables and the eta / active-space scans."""
import csv,os,re,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
EXE=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch/agave_batch').resolve()
MC=ROOT/'tests/mp2/multicomponent/data'
import csv,os,re,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
EXE=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch/agave_batch').resolve()
MC=ROOT/'tests/mp2/multicomponent/data'
BASE=(ROOT/'tests/propagator/data/h2o_h3o_propagator.inp').read_text()
BASE=re.sub(r'(?m)^  CI_LEVEL .*','  CI_LEVEL PROTON_CI',BASE)
ENV=dict(os.environ,OMP_NUM_THREADS='1')
def run(extra):
    w=Path(tempfile.mkdtemp(prefix='agave-out-'))
    for f in ('BASIS','oxygen.xyz'): shutil.copy(MC/f,w/f)
    t=BASE.replace('  PRINT_SPIN_ANALYSIS','  ETA_SCAN YES\n  ACTIVE_SPACE_SCAN YES\n  PRINT_SPIN_ANALYSIS').replace('OUTPUT h2o_h3o_propagator',extra+'\nDELTA_SCF ON\nOUTPUT job')
    (w/'job.inp').write_text(t)
    p=subprocess.run([str(EXE),'job.inp'],cwd=w,env=dict(ENV,AGAVE_BASIS=str(w/'BASIS')),text=True,capture_output=True,timeout=900)
    assert p.returncode==0,p.stderr
    return w,p.stdout
w,out=run('SAVE_ALL ON\nSAVE_ALL_ZIP ON')
TABLES=['propagator_fock','propagator_routes','propagator_certification','propagator_poles','propagator_eta','propagator_active_space','delta_scf','proton_affinity']

# 1. export from the .agvchk alone reproduces the CSVs the run wrote, byte for byte
ex=w/'exported'
p=subprocess.run([str(EXE),str(w/'job.agvchk'),'--export-tables',str(ex)],text=True,capture_output=True)
assert p.returncode==0,p.stderr
for t in TABLES:
    assert (ex/f'job_{t}.csv').read_bytes()==(w/f'job_{t}.csv').read_bytes(),t
assert not (ex/'job_propagator_spectrum.csv').exists()          # regenerated from poles and eta, not embedded
print('export-tables from .agvchk == files written by the run:',len(TABLES),'tables: PASS',flush=True)

# 2. criteria rows: certification-type tables are listed, data tables are not
cert=list(csv.DictReader((w/'job.certification.csv').read_text().splitlines()[1:]))
names={r['criterion'].split('.')[0] for r in cert}
assert {'propagator_certification','delta_scf','proton_affinity'}<=names,names
assert not names&{'propagator_fock','propagator_routes','propagator_poles'},names
assert {r['scope'] for r in cert if r['criterion'].startswith('propagator_')}=={'PROPERTIES'}
print('certification.csv: criteria rows for propagator/affinity tables, none for data tables: PASS',flush=True)

# 3. SAVE_ALL: folder with the .agvchk at the root, the input, tables and tex; and the zip
d=w/'job_resultados'
assert 'SAVE_ALL: ' in out,out[-600:]
for f in ['job.agvchk','job.inp','job.certification.csv','job.properties.tex','job_proton_affinity.csv','job_propagator_poles.csv','job_summary.txt']:
    assert (d/f).exists(),f
assert (w/'job_resultados.zip').exists()
z=subprocess.run(['unzip','-l',str(w/'job_resultados.zip')],text=True,capture_output=True).stdout
assert 'job_resultados/job.agvchk' in z
assert 'propagator' in (d/'job.properties.tex').read_text()
print('SAVE_ALL folder, input copy, tex and zip: PASS',flush=True)

# 4. --export-all from the .agvchk alone rebuilds the tables, csv and tex it can regenerate
lone=Path(tempfile.mkdtemp(prefix='agave-lone-')); shutil.copy(w/'job.agvchk',lone/'job.agvchk')
p=subprocess.run([str(EXE),str(lone/'job.agvchk'),'--export-all',str(lone/'all')],text=True,capture_output=True)
assert p.returncode==0,p.stderr
for f in ['job.agvchk','job_propagator_poles.csv','job_proton_affinity.csv','job.certification.csv','job.properties.tex']: assert (lone/'all'/f).exists(),f
assert (lone/'all/job_propagator_poles.csv').read_bytes()==(w/'job_propagator_poles.csv').read_bytes()
print('--export-all from a lone .agvchk: PASS',flush=True)

# 5. keys out of range are rejected; a missing archive is an error
for bad in ('SAVE_ALL MAYBE','SAVE_ALL_ZIP 2'):
    q=Path(tempfile.mkdtemp(prefix='agave-bad-')); shutil.copy(MC/'BASIS',q/'BASIS'); shutil.copy(MC/'oxygen.xyz',q/'oxygen.xyz')
    (q/'job.inp').write_text(BASE.replace('OUTPUT h2o_h3o_propagator',bad+'\nOUTPUT job'))
    r=subprocess.run([str(EXE),'job.inp'],cwd=q,env=dict(ENV,AGAVE_BASIS=str(q/'BASIS')),text=True,capture_output=True,timeout=300)
    assert 'AGAVE INPUT ERROR' in r.stdout+r.stderr,bad
r=subprocess.run([str(EXE),str(lone/'none.agvchk'),'--export-tables',str(lone/'x')],text=True,capture_output=True)
assert r.returncode!=0 and 'EXPORT ERROR' in r.stderr
print('SAVE_ALL keys rejected, missing archive reported: PASS',flush=True)

# 6. review findings: never write over the source dir; a second export neither nests the old zip nor mixes generations;
#    trailing slash is accepted; separate SCF runs under one table name stay distinguishable
r=subprocess.run([str(EXE),str(w/'job.agvchk'),'--export-all',str(w)],text=True,capture_output=True)
assert r.returncode!=0 and 'results directory' in r.stderr and (w/'job.agvchk').stat().st_size>1000,r.stderr
print('export-all into the source directory refused, sources intact: PASS',flush=True)
r=subprocess.run([str(EXE),str(w/'job.agvchk'),'--export-all',str(lone/'all')+'/','--zip'],text=True,capture_output=True)
assert r.returncode==0,r.stderr
assert (lone/'all.zip').exists()
(lone/'all/job.certification.csv').write_text('stale')             # an older export in the directory
r=subprocess.run([str(EXE),str(lone/'job.agvchk'),'--export-all',str(lone/'all'),'--zip'],text=True,capture_output=True)
assert r.returncode==0,r.stderr
assert (lone/'all/job.certification.csv').read_text()!='stale'     # regenerated, not mixed
z=subprocess.run(['unzip','-l',str(lone/'all.zip')],text=True,capture_output=True).stdout
assert not [l for l in z.splitlines()[3:-2] if l.split()[-1].endswith('.zip')],z
print('export-all: trailing slash, zip, reuse of a directory: PASS',flush=True)
w2,_=run('SAVE_ALL ON\nSAVE_ALL_ZIP ON')   # a second run in a fresh dir has no old zip; run twice in the same dir:
p=subprocess.run([str(EXE),'job.inp'],cwd=w,env=dict(ENV,AGAVE_BASIS=str(w/'BASIS')),text=True,capture_output=True,timeout=900)
assert p.returncode==0,p.stderr
z=subprocess.run(['unzip','-l',str(w/'job_resultados.zip')],text=True,capture_output=True).stdout
assert not [l for l in z.splitlines()[3:-2] if l.split()[-1].endswith('.zip')] and not (w/'job_resultados/job_resultados.zip').exists()
print('SAVE_ALL_ZIP twice: the old zip is not packed inside the new one: PASS',flush=True)
