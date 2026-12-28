#!/usr/bin/env python3
"""Apantallamientos NMR GIAO, HF y ADFT de capa cerrada (src/NMR.cpp).
(a) integrales S10 H10 H01 H11 J10 K10 J10_3C contra cuadratura + diferencias finitas en B (nmr_run.cpp)
(b) tensores contra pyscf 2.15.1 (pyscf-properties, misma base DZVP cartesiana y geometria)
(c) molecula rotada y trasladada 9 bohr: mismos iso (independencia del origen) y tensores rotados
(d) ADFT (Dirac-VWN, AUX GENERATED) contra deMon2k 6.3.5 (VWN, GEN-A2*)
(e) referencia sin restriccion rechazada"""
import math,os,re,subprocess,sys
sys.path.insert(0,os.path.dirname(__file__))
import freq_util as u
bad=[]
def rep(name,err,tol):
    ok=err<=tol; print(f'{name} | {err:.2e} | {tol:.0e} | {"PASS" if ok else "FAIL"}',flush=True)
    if not ok: bad.append(name)
p=subprocess.run([str(u.build('nmr_run'))],capture_output=True,text=True,timeout=2400); assert p.returncode==0,p.stdout+p.stderr
rows=p.stdout.split('\n')[:-1]; assert len(rows)==7,p.stdout
for l in rows:
    k,err,big=l.split(); assert float(big)>0.1,l
    rep(f'{k} analitica vs numerica',float(err),2e-6)

def run(tag,atoms,ne,scf='Hartree-Fock',extra=''):
    tol='TOLERANCE 1e-10\nRESIDUAL_TOLERANCE 1e-8\n' if scf=='Hartree-Fock' else 'TOLERANCE 1e-7\n'
    w=u.job(tag,atoms,u.ADPTB,f'BASIS ELECTRON DZVP\n{extra}GAS ELECTRON ALPHA {ne}\nGAS ELECTRON BETA {ne}\nSCF {scf}\n{tol}MAX_CYCLES 200\nNMR ON\n')
    env=dict(os.environ,OMP_NUM_THREADS='1',AGAVE_BASIS=str(w/'BASIS'),AGAVE_LANG='en')
    return subprocess.run([str(u.EXE),'job.inp'],cwd=w,env=env,text=True,capture_output=True,timeout=2400).stdout
def shields(out):
    iso=[float(v) for v in re.findall(r'^NMR: atom=\d+ \S+ iso=(\S+)',out,re.M)]
    ten=[[float(v) for v in m.split()] for m in re.findall(r'^NMR TENSOR \d+:(.*)$',out,re.M)]
    assert iso and len(iso)==len(ten),out[-1500:]
    return iso,ten
H2O=[('O',0,0,0.1173),('H',0,0.7572,-0.4692),('H',0,-0.7572,-0.4692)]
CO=[('C',0,0,0),('O',0,0,1.128)]
REF={'h2o':[(335.6853,[318.616,0,0,0,365.466,0,0,0,322.974]),(31.3254,[23.947,0,0,0,39.047,-8.172,0,-9.245,30.983]),(31.3254,[23.947,0,0,0,39.047,8.172,0,9.245,30.983])],
     'co':[(-22.9506,[-169.873,0,0,0,-169.873,0,0,0,270.893]),(-84.4914,[-331.955,0,0,0,-331.955,0,0,0,410.436])]}
base={}
for tag,at,ne in (('h2o',H2O,5),('co',CO,7)):
    iso,ten=base[tag]=shields(run(tag,at,ne))
    rep(f'{tag} iso vs pyscf (ppm)',max(abs(a-r[0]) for a,r in zip(iso,REF[tag])),2e-3)
    rep(f'{tag} tensor vs pyscf (ppm)',max(abs(a-b) for t,r in zip(ten,REF[tag]) for a,b in zip(t,r[1])),2e-3)
def mul(a,b): return [[sum(a[i][k]*b[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
c,s=math.cos(0.7),math.sin(0.7); d,e=math.cos(-1.9),math.sin(-1.9)
R=mul([[c,-s,0],[s,c,0],[0,0,1]],[[1,0,0],[0,d,-e],[0,e,d]])
T=(3.1,-2.4,2.7)
moved=[(a,*[sum(R[i][k]*v[k] for k in range(3))+T[i] for i in range(3)]) for a,*v in H2O]
iso,ten=shields(run('h2o_moved',moved,5))
rep('h2o movida: iso (ppm)',max(abs(a-b) for a,b in zip(iso,base['h2o'][0])),2e-3)
worst=0
for t,t0 in zip(ten,base['h2o'][1]):
    rot=mul(mul(R,[t0[0:3],t0[3:6],t0[6:9]]),[list(x) for x in zip(*R)])
    worst=max(worst,max(abs(t[3*i+j]-rot[i][j]) for i in range(3) for j in range(3)))
rep('h2o movida: tensor rotado (ppm)',worst,2e-3)
DEMON={'h2o':[338.45,31.52,31.52],'co':[-7.68,-73.31]}
for tag,at,ne in (('h2o',H2O,5),('co',CO,7)):
    iso=shields(run(tag+'_adft',at,ne,'Dirac-VWN','AUX_BASIS GENERATED\nGRID 99x590\n'))[0]
    rep(f'{tag} adft iso vs deMon (ppm)',max(abs(a-b) for a,b in zip(iso,DEMON[tag])),0.03)
out=run('h2o_u',H2O,5,extra='REFERENCE U\n')
rep('referencia U rechazada',0 if 'NMR: FAILED failure=only closed shell' in out else 1,0)
print('test_nmr:','FAIL '+str(bad) if bad else 'PASS'); sys.exit(bool(bad))
