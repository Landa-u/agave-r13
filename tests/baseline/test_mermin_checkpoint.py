#!/usr/bin/env python3
"""Checkpoint ida y vuelta con Mermin/ROKS: energia, A, ocupaciones, Fock real (FTRUE) y gradiente se reproducen al reiniciar; esquema 12 exige FTRUE, el 11 sin el avisa."""
import os,re,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
EXE=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch/agave_batch').resolve()
WORK=Path(tempfile.mkdtemp(prefix='agave-mermin-ck-'))
DATA=ROOT/'tests/mp2/multicomponent/data'
def run(name,eb,ref,therm,restart=None,grad=True,ck=None):
    w=WORK/name;w.mkdir();shutil.copy(DATA/'BASIS',w/'BASIS');shutil.copy(DATA/'water.xyz',w/'water.xyz')
    if ck: (w/'in.agvchk').write_text(ck)
    rs='RESTART_CHECKPOINT in.agvchk\n' if ck else ''
    (w/'job.inp').write_text(f'GEOMETRY XYZ water.xyz\nBASIS ELECTRON MINIMAL-MC-MP2\nAUX_BASIS GENERATED\nGRID 75x302\nQUANTUM_HYDROGENS NONE\nGAS ELECTRON ALPHA 5\nGAS ELECTRON BETA {eb}\nSCF Dirac-VWN\nREFERENCE {ref}\nTOLERANCE 1e-8\nMAX_CYCLES 100\n{therm}{"GRADIENT ANALYTICAL" if grad else ""}\n{rs}OUTPUT res\nEND\n')
    r=subprocess.run([str(EXE),'job.inp'],cwd=w,env=dict(os.environ,OMP_NUM_THREADS='8',AGAVE_BASIS=str(w/'BASIS')),text=True,capture_output=True,timeout=1800)
    return w,r.stdout+r.stderr
def summary(w):
    s=(w/'res_summary.txt').read_text();m=re.search(r'Helmholtz free energy A \(Eh\): (\S+)',s)
    return float(re.search(r'Final energy: (\S+)',s).group(1)),float(m.group(1)) if m else None
def occ(w): return [list(map(float,l.split()[1:])) for l in (w/'res.agvchk').read_text().splitlines() if l.startswith('OCC ')]
def ftrue(w): return re.findall(r'^FTRUE 1\nMATRIX FT\d \d+ \d+\n(?:.*\n)+?(?=ENDSPIN|FTRUE)',(w/'res.agvchk').read_text(),re.M)
def grad(w): return [tuple(map(float,x)) for x in re.findall(r'^\d+,\w+,(\S+),(\S+),(\S+),ANALYTICAL',(w/'res.agvchk').read_text(),re.M)][-3:]   # el archivo reiniciado arrastra los bloques previos
def same(a,b,tol):
    a=[x for u in a for x in u];b=[x for u in b for x in u]
    return len(a)==len(b) and all(abs(x-y)<tol for x,y in zip(a,b))
def roundtrip(label,eb,ref,therm,gradient):
    w1,_=run(label+'1',eb,ref,therm,grad=gradient);ck=(w1/'res.agvchk').read_text()
    w2,out=run(label+'2',eb,ref,therm,grad=gradient,ck=ck)
    e1,a1=summary(w1);e2,a2=summary(w2)
    assert abs(e1-e2)<1e-12 and (a1==a2 or abs(a1-a2)<1e-12),(label,e1,e2,a1,a2)
    o1,o2=occ(w1),occ(w2);assert o1 and same(o1,o2,1e-14),(label,'ocupaciones')
    if gradient: assert same(grad(w1),grad(w2),1e-9),(label,grad(w1),grad(w2))
    if ref=='ROKS':
        f1,f2=ftrue(w1),ftrue(w2);assert len(f1)==2 and f1==f2,(label,'FTRUE',len(f1),len(f2))
    print(f'{label}: E={e1:.10f} A={a1} igual al reiniciar (E,A,ocupaciones{",FTRUE" if ref=="ROKS" else ""}{",gradiente" if gradient else ""}): PASS',flush=True)
    return w1
roundtrip('mermin_R',5,'R','MERMIN ON\nTEMPERATURE 3000\n',True)
roundtrip('mermin_U',4,'U','MERMIN ON\nTEMPERATURE 3000\n',True)
w=roundtrip('roks',4,'ROKS','',True)
roundtrip('mermin_roks',4,'ROKS','MERMIN ON\nTEMPERATURE 3000\n',False)
# esquema 12: FTRUE obligatorio; un ROKS sin Fock real se rechaza
txt=(w/'res.agvchk').read_text();assert txt.startswith('AGAVE_VISUAL_CHECKPOINT 12\n')
strip=lambda t,rep:re.sub(r'^FTRUE 1\nMATRIX FT\d \d+ \d+\n(?:.*\n)+?(?=ENDSPIN)',rep,t,flags=re.M)
_,out=run('nofock12',4,'ROKS','',grad=False,ck=strip(txt,'FTRUE 0\n'))
assert 'ROKS checkpoint without true Fock' in out and 'AGAVE RESTART WARNING' not in out,out[-500:]
_,out=run('nokey12',4,'ROKS','',grad=False,ck=strip(txt,''))
assert 'missing FTRUE' in out,out[-500:]
print('esquema 12 sin Fock real: rechazado: PASS',flush=True)
# solo esquema 12: el 11 se rechaza
old=txt.replace('AGAVE_VISUAL_CHECKPOINT 12','AGAVE_VISUAL_CHECKPOINT 11',1)
_,out=run('old11',4,'ROKS','',grad=False,ck=old)
assert 'only schema 12' in out,out[-500:]
print('esquema 11: rechazado: PASS',flush=True)
