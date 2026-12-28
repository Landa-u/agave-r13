#!/usr/bin/env python3
"""Correlacion con un espin de densidad ajustada <=0: cuenta como cero (como MAX(0,RHO) de deMon2k) con potencial y nucleo nulos.
Funcional contra derivadas numericas, O triplete contra deMon2k en la misma malla y gradiente de H2O+ UKS y ROKS por diferencias finitas."""
import sys;sys.path.insert(0,__import__('os').path.dirname(__file__))
import os,re,shutil,subprocess
import freq_util as u
def run(name,atoms,ea,eb,extra='',ref='U'):
    w=u.job(name,atoms,u.ADPTB,f'BASIS ELECTRON DZVP\nAUX_BASIS GENERATED\nGRID 75x302\n{extra}GAS ELECTRON ALPHA {ea}\nGAS ELECTRON BETA {eb}\nSCF Dirac-VWN\nREFERENCE {ref}\nTOLERANCE 1e-8\nMAX_CYCLES 200\n')
    r=subprocess.run([str(u.EXE),'job.inp'],cwd=w,env=dict(os.environ,OMP_NUM_THREADS='2',AGAVE_BASIS=str(w/'BASIS')),text=True,capture_output=True,timeout=1500)
    s=(w/'result_summary.txt').read_text(); assert 'Certified final matrices: YES' in s,(name,(r.stdout+r.stderr)[-800:])
    return float(re.search(r'Final energy: (\S+)',s).group(1)),w
# 1. funcional: E, v y nucleo coherentes; con beta negativa, E continua y nada depende de beta
P=[(.1,.1),(.1,.02),(1e-3,2e-4),(.02,.1),(.1,-1e-3),(1e-3,-1e-5),(-1e-3,.1),(-1e-5,1e-3)]
o=subprocess.run([str(u.build('open_shell_corr_run'))],input='\n'.join('%g %g'%p for p in P+[(.1,1e-9),(.1,0)]),text=True,capture_output=True,check=True).stdout.splitlines()
R=[list(map(float,l.split())) for l in o]
for p,r in zip(P,R):
    for x,y in zip(r[1:6],r[6:11]): assert abs(x-y)<=2e-4*max(abs(x),abs(y))+1e-12,(p,r)
assert R[4][0]==R[9][0]!=0 and abs(R[8][0]-R[9][0])<1e-9 and R[4][2]==R[4][4]==R[4][5]==0,(R[4],R[8],R[9])
print('E, v y nucleo coherentes con beta<=0: PASS',flush=True)
# 2. deMon2k 6.3.5: UKS, VWN, DZVP cartesiana, GEN-A2*, (75,302) sin poda, Euler-Maclaurin, pesos de Becke
e,_=run('o3',[('O',0,0,0)],5,3,'GRID_RADIAL EULER-MACLAURIN\n'); d=-74.514549983
print(f'O triplete: {e:.9f} deMon {d:.9f} dif {e-d:+.1e}',flush=True)
assert abs(e-d)<1e-7,(e,d)
# 3. gradiente de H2O+ (antes del cambio: residuo 3.6e-4 en UKS)
def geo(k): return [('O',0,0,0.01*k),('H',0,0.757,0.586),('H',0,-0.757,0.586)]
for ref in ('U','ROKS'):
    _,w=run('g'+ref,geo(0),5,4,'GRADIENT ANALYTICAL\n',ref)
    an=float(re.findall(r'^\d+,\w+,\S+?,\S+?,(\S+?),ANALYTICAL',(w/'result.agvchk').read_text(),re.M)[0])
    v={k:run(f'g{ref}{k}',geo(k),5,4,ref=ref)[0] for k in (-2,-1,1,2)}
    fd=(8*(v[1]-v[-1])-(v[2]-v[-2]))/(12*0.01/u.ANG)
    print(f'H2O+ {ref} z(O): analitico {an:.7f} FD {fd:.7f} dif {an-fd:+.1e}',flush=True)
    assert abs(an-fd)<1e-5,(ref,an,fd)
print('PASS',flush=True); shutil.rmtree(u.WORK)
