#!/usr/bin/env python3
"""Gate Radial-2: the Radial tab of the Angular output in the real GUI, headless (Qt offscreen).
Batch runs Angular on OH- with one quantum proton and writes the .agvchk; the GUI opens it and the tab shows
the profile of each species with its marks, the norm check, the unit switch and log rho."""
import entorno   # config propia
import csv,os,re,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
GUI=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-gui/agave').resolve()
BATCH=Path(sys.argv[2] if len(sys.argv)>2 else ROOT/'src/build-batch/agave_batch').resolve()
if not GUI.exists() or not BATCH.exists(): print('SKIP: binaries not built:',GUI,BATCH); sys.exit(0)
MC=ROOT/'tests/mp2/multicomponent/data'
w=Path(tempfile.mkdtemp(prefix='agave-gui-radial-'))
for f in ('BASIS','oxygen.xyz'): shutil.copy(MC/f,w/f)
(w/'job.inp').write_text('GEOMETRY XYZ oxygen.xyz\nBASIS ELECTRON MINIMAL-MC-MP2\nBASIS PROTON MINIMAL-MC-MP2\nSCF Hartree-Fock\nTOLERANCE 1e-8\nRESIDUAL_TOLERANCE 1e-5\nDENSITY_TOLERANCE 1e-4\nDIIS ON\nDAMPING ON\nMIXING 0.15\nMAX_CYCLES 120\nQUANTUM_HYDROGENS NONE\nGAS ELECTRON ALPHA 5\nGAS ELECTRON BETA 5\nGAS PROTON ALPHA 1\nGAS PROTON BETA 0\nREFERENCE U\nMP2 OFF\nSTATIC_ANALYSIS ON\nSTATIC_ORIGIN 1\nOUTPUT result\nEND\n')
env=dict(os.environ,OMP_NUM_THREADS='1',AGAVE_BASIS=str(w/'BASIS'))
b=subprocess.run([str(BATCH),'job.inp'],cwd=w,env=env,text=True,capture_output=True,timeout=600)
assert b.returncode==0 and (w/'result.agvchk').exists() and (w/'result_angular_radial.csv').exists(),(b.stdout+b.stderr)[-800:]
rows=list(csv.DictReader((w/'result_angular_radial.csv').read_text().splitlines()))
names=sorted({x['species'] for x in rows})
assert len(names)==2 and names[0].startswith('ELECTRON') and names[1].startswith('PROTON'),names
cert=list(csv.DictReader((w/'result.certification.csv').read_text().splitlines()[1:]))
val={x['detail'].split('term=')[1].split(';')[0]:float(x['value']) for x in cert if x['criterion']=='static_analysis.value'}
sta={x['detail'].split('term=')[1].split(';')[0]:x['status'] for x in cert if x['criterion']=='static_analysis.value'}

e=dict(env,QT_QPA_PLATFORM='offscreen',AGAVE_SELFTEST_OPEN=str(w/'job.inp'),AGAVE_SELFTEST_SAVE=str(w/'saved.inp'),AGAVE_SELFTEST_RADIAL=str(w/'result.agvchk'))
if len(sys.argv)>3: e['AGAVE_SELFTEST_RADIALSHOT']=sys.argv[3]
r=subprocess.run([str(GUI)],cwd=w,env=e,text=True,capture_output=True,timeout=600)
assert r.returncode==0,r.stderr[-800:]
R={l.split(' | ')[0].split()[1]:dict(p.split(' ',1) for p in l.split(' | ')[1:]) for l in r.stderr.splitlines() if l.startswith('RAD ')}
def plot(text): return dict(re.findall(r'(points|curves|xmax|log|unit|peak) (\S+)',text),marks=re.search(r'marks (.*) peak ',text).group(1))   # mark labels have spaces
def marks(text): return {m.rsplit(':',1)[0]:float(m.rsplit(':',1)[1]) for m in plot(text)['marks'].split(';')}

assert R['empty']['species']=='' and plot(R['empty']['density'])['points']=='0' and R['empty']['badge']=='-',R['empty']
print('Radial tab, nothing loaded: empty, no badge: PASS',flush=True)

L=R['loaded']
assert L['species']==','.join(sorted(names,key=lambda n:[x['species'] for x in rows].index(n))) and L['shown'].startswith('ELECTRON'),L   # electrons by default
for i,name in enumerate(L['species'].split(',')):
    S=R[f'species{i}'];n=sum(x['species']==name for x in rows);d,q=plot(S['density']),plot(S['distribution'])
    assert S['shown']==name and d['points']==q['points']==str(n) and d['curves']==q['curves']=='3',(name,S)   # total, alpha, beta: unrestricted
    md,mq=marks(S['density']),marks(S['distribution'])
    for k,key in (('⟨r⟩','r_mean'),('r 99.9 %','r_99.9_percent')):
        assert abs(md[k]-val[f'{name}.{key}'])<1e-5 and abs(mq[k]-val[f'{name}.{key}'])<1e-5,(name,k,md,mq)
    assert abs(md['max']-val[f'{name}.r_rho_max'])<1e-5 and abs(mq['max']-val[f'{name}.r_radial_max'])<1e-5,(name,md,mq)
    assert abs(float(d['xmax'])-1.25*val[f'{name}.r_99.9_percent'])<1e-4,(name,d)
    passed=sta[f'{name}.radial_norm_residual']=='GRID_CHECK_PASSED'
    assert S['badge']==('GRID CHECK PASSED' if passed else 'GRID NOT CONVERGED') and ('does not integrate' in S['check'])==(not passed),(name,S)
    assert S['readout'].startswith('r = ') and 'bohr⁻¹' in S['readout'],S['readout']
print('Radial tab from the .agvchk: one species at a time, alpha and beta over the total, marks at <r>, r 99.9 % and each maximum as batch reports them, norm badge: PASS',flush=True)

A,B0=R['angstrom'],R['species0'];a=0.529177
da,d0=plot(A['density']),plot(B0['density'])
assert da['unit']=='Å' and d0['unit']=='bohr' and abs(float(da['xmax'])/float(d0['xmax'])-a)<1e-4,(da,d0)
assert abs(float(da['peak'])/float(d0['peak'])-a**-3)<1e-3 and abs(float(plot(A['distribution'])['peak'])/float(plot(B0['distribution'])['peak'])-1/a)<1e-3,(A,B0)
assert plot(R['log']['density'])['log']=='1' and plot(R['log']['distribution'])['log']=='0' and plot(R['log']['density'])['unit']=='bohr',R['log']
print('Unit switch converts r and both densities; log applies to the density plot only: PASS',flush=True)
