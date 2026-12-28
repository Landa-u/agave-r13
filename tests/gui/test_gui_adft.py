#!/usr/bin/env python3
"""Gate ADFT in Telemetry: the ADFT card of the SCF tab in the real GUI, headless (Qt offscreen).
Batch runs an ADFT SCF and writes scf_adft_minmax per cycle; the GUI runs the same input on its worker and the two
charts of the card hold the same numbers: fit RMS and Min-Max gap over their tolerances (log10, an exact zero at the
floor) and the two bounds of the fitted Coulomb energy. A Hartree-Fock run shows no card."""
import entorno   # config propia
import csv,math,os,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
GUI=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-gui/agave').resolve()
BATCH=Path(sys.argv[2] if len(sys.argv)>2 else ROOT/'src/build-batch/agave_batch').resolve()
if not GUI.exists() or not BATCH.exists(): print('SKIP: binaries not built:',GUI,BATCH); sys.exit(0)
MC=ROOT/'tests/mp2/multicomponent/data'
JOB=('GEOMETRY XYZ mol.xyz\nBASIS ELECTRON MINIMAL-MC-MP2\nSCF %s\nREFERENCE R\nTOLERANCE 1e-8\nRESIDUAL_TOLERANCE 1e-5\nDENSITY_TOLERANCE 1e-4\n'
     'DIIS ON\nDAMPING ON\nMIXING 0.15\nMAX_CYCLES 200\nQUANTUM_HYDROGENS NONE\nGAS ELECTRON ALPHA 4\nGAS ELECTRON BETA 4\nMP2 OFF\nOUTPUT result\nEND\n')
def run(method,shot=None):
    w=Path(tempfile.mkdtemp(prefix='agave-gui-adft-'))
    shutil.copy(MC/'BASIS',w/'BASIS'); shutil.copy(MC/'oxygen.xyz',w/'mol.xyz'); (w/'job.inp').write_text(JOB%method)
    env=dict(os.environ,OMP_NUM_THREADS='1',AGAVE_LANG='en',AGAVE_BASIS=str(w/'BASIS'))
    b=subprocess.run([str(BATCH),'job.inp'],cwd=w,env=env,text=True,capture_output=True,timeout=600)
    assert b.returncode==0,(b.stdout+b.stderr)[-800:]
    e=dict(env,QT_QPA_PLATFORM='offscreen',XDG_CONFIG_HOME=str(w/'cfg'),AGAVE_THEME='dark',AGAVE_SELFTEST_OPEN=str(w/'job.inp'),AGAVE_SELFTEST_ADFT='1')
    if shot: e['AGAVE_SELFTEST_ADFTSHOT']=shot
    r=subprocess.run([str(GUI)],cwd=w,env=e,text=True,capture_output=True,timeout=900)
    assert r.returncode==0,r.stderr[-800:]
    R={l.split(' | ')[0].split()[1]:dict(p.split(' ',1) for p in l.split(' | ')[1:]) for l in r.stderr.splitlines() if l.startswith('ADF ')}
    table={}   # column -> values by cycle, as batch wrote them
    for x in csv.DictReader((w/'result.certification.csv').read_text().splitlines()[1:]):
        if x['criterion'].startswith('scf_adft_minmax.'): table.setdefault(x['criterion'].split('.',1)[1],[]).append(float(x['value']))
    return R,table
def curves(text): return {c.split('=')[0]:[float(v) for v in c.split('=')[1].split(',') if v] for c in text.split(' ; ')} if text.strip() else {}
def close(a,b,tol): return len(a)==len(b) and all(abs(x-y)<=tol*max(1.0,abs(y)) for x,y in zip(a,b))

R,T=run('Dirac-VWN',sys.argv[3] if len(sys.argv)>3 else None)
I,N=R['idle'],R['run']
assert I['shown']=='0',I   # the bounds card comes with an ADFT run
assert curves(I['criteria']).get('fit RMS',[])==[] and curves(I['bounds']).get('current fit',[])==[],I
print('Before the run: no bounds card, nothing drawn: PASS',flush=True)

n=len(T['minmax_gap']); assert n>=3 and N['cycles'].split()[0]==str(n) and N['cycles'].endswith('converged 1'),(n,N['cycles'])
B=curves(N['bounds'])
assert close(B['previous fit'],T['coulomb_lower'],1e-9) and close(B['current fit'],T['coulomb_upper'],1e-9),(B,T['coulomb_lower'],T['coulomb_upper'])
print('Coulomb bounds: every cycle (%d), the numbers of the batch table: PASS'%n,flush=True)

C=curves(N['criteria'])
want=lambda col,tol:[math.log10(max(1e-16,abs(v)/t)) for v,t in zip(T[col],T[tol])]
gap,fit=want('minmax_gap','minmax_tolerance'),want('fitting_residual_rms','fit_tolerance')
# a gap or residual at rounding level differs between two runs: compare where it is resolved, and the met/unmet side everywhere
assert len(C['Min–Max gap'])==len(C['fit RMS'])==n,C
for name,ref in (('Min–Max gap',gap),('fit RMS',fit)):
    for got,exp in zip(C[name],ref):
        assert (got>0)==(exp>0),(name,got,exp)
        if exp>-4: assert abs(got-exp)<1e-6,(name,got,exp)
assert min(C['Min–Max gap'])>=-16 and max(gap)>0 and max(C['Min–Max gap'])>0,C   # unmet early, never below the floor
print('Fit and Min-Max over their tolerances: log10, same side of the line as batch, floor at 1e-16: PASS',flush=True)

assert N['shown']=='1' and N['hbar']=='0',N
cw,ch=map(int,N['size'].split()[0].split('x')); bw,bh=map(int,N['size'].split()[1].split('x'))
assert min(cw,bw)>=170 and min(ch,bh)>=96,N['size']
print('At 1366x768 the card shows both charts with no horizontal bar: PASS',flush=True)

R,T=run('Hartree-Fock')
assert R['idle']['shown']=='0' and R['run']['shown']=='0' and not T,R
assert set(curves(R['run']['criteria']))=={'ΔΦ','Residual'},R['run']['criteria']
print('Hartree-Fock: no bounds card, only ΔΦ and residual, no batch table: PASS',flush=True)
