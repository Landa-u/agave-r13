#!/usr/bin/env python3
"""TD-DFT triplete (TD_SPIN TRIPLET) contra RT-ADFT UKS con impulso delta de signo opuesto en alfa y beta.
La referencia no usa el nucleo ADFT: propaga el potencial sin linealizar (spin_kick_run.cpp llama a RTADFT::Step).
Control: el mismo programa con impulso de igual signo contra el singlete. H2 y H2O, DZVP, Dirac-VWN, 75x302.
kappa pequena: si el impulso cambia de signo la densidad ajustada (H2 x: desde 3e-4) la frecuencia salta 9e-4 Eh; por eso se exige w(kappa)=w(kappa/2).
AGAVE_MOLS=H2 o H2O corre solo una molecula."""
import sys;sys.path.insert(0,__import__('os').path.dirname(__file__))
import csv,os,shutil,subprocess
from concurrent.futures import ThreadPoolExecutor
from math import sin,cos,pi
from pathlib import Path
import adpt_util as u
ROOT=u.ROOT; BUILD=u.EXE.parent; W=Path(u.tmp('agave-triplete-')); H2=u.diatomic('H','H',0.7414)
TIGHT='RESIDUAL_TOLERANCE 1e-8\nDENSITY_TOLERANCE 1e-8\n'; AS=24.188843265857
objs=[str(o) for o in sorted(BUILD.glob('*.o')) if o.name!='main.o']
cmd=['g++','-std=gnu++11','-O2','-fopenmp','-DBATCH','-DAGAVE_OPENMP','-I',str(ROOT/'src'),str(ROOT/'tests/baseline/spin_kick_run.cpp')]+objs+['-llapacke','-llapack','-lblas','-o',str(W/'spin_kick_run')]
for attempt in range(3):
    p=subprocess.run(cmd,text=True,capture_output=True)
    if p.returncode==0: break
assert p.returncode==0,p.stderr[-2000:]
# ajuste lineal, el mismo de test_rt_adft
src=(Path(__file__).parent/'test_rt_adft.py').read_text()
exec(src[src.index('def solve'):src.index('def response')])

def td(tag,geom,n,spin,nstates):
    _,out=u.run(tag,geom,'DZVP','Dirac-VWN','R',n,n,str(W),adpt=TIGHT+f'TDDFT ON\nTD_TOLERANCE 1e-7\nTD_NSTATES {nstates}\nTD_SPIN {spin}\n')
    assert 'TDDFT POSTPROCESS: COMPLETED' in out,(tag,out[-1500:])
    return [float(r['E_Eh']) for r in csv.DictReader(open(W/tag/'res_tddft_states.csv'))]
def rt(tag,geom,n,kick,sb,dt,time):
    """filas (t, dmu xyz, dm xyz)"""
    w=W/tag; w.mkdir(); (w/'g.xyz').write_text(geom); shutil.copy(u.LIB,w/'BASIS')
    (w/'job.inp').write_text(f'GEOMETRY XYZ g.xyz\nQUANTUM_HYDROGENS NONE\nBASIS ELECTRON DZVP\nAUX_BASIS GENERATED\nGRID 75x302\nGAS ELECTRON ALPHA {n}\nGAS ELECTRON BETA {n}\nSCF Dirac-VWN\nREFERENCE R\nTOLERANCE 1e-8\n{TIGHT}MAX_CYCLES 150\nOUTPUT res\nEND\n')
    env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',AGAVE_BASIS=str(w/'BASIS'),AGAVE_LANG='en')
    p=subprocess.run([str(W/'spin_kick_run'),'job.inp',str(dt),str(int(time*AS/dt))]+[str(k) for k in kick]+[str(sb)],cwd=w,env=env,text=True,capture_output=True,timeout=7200)
    rows=[list(map(float,l.split()[1:8])) for l in p.stdout.splitlines() if l.startswith('SK ')]
    assert p.returncode==0 and len(rows)==int(time*AS/dt),(tag,p.stdout[-1500:],p.stderr[-500:])
    return rows

def fit(rows,col,roots):
    """y = suma a_n sin(w_n t): amplitudes con w fijas en las raices, luego w libres para las excitadas."""
    t=[r[0] for r in rows]; y=[r[col] for r in rows]
    w=[]
    for x in sorted(roots):
        if not w or x-w[-1]>1e-5: w.append(x)
    a=lsq([[sin(x*s) for x in w] for s in t],y)
    big=lambda a:[i for i in range(len(a)) if abs(a[i])>5e-3*max(map(abs,a))]
    keep=big(a)
    while True:   # se podan los modos que el ajuste libre apaga o desplaza, y se repite
        w0=[w[i] for i in keep]; q=list(w0); b=[a[i] for i in keep]; n=len(q)
        for _ in range(20):
            R=[v-sum(p*sin(x*s) for p,x in zip(b,q)) for s,v in zip(t,y)]
            d=lsq([[sin(x*s) for x in q]+[p*s*cos(x*s) for p,x in zip(b,q)] for s in t],R)
            b=[p+e for p,e in zip(b,d)]; q=[x+e for x,e in zip(q,d[n:])]
        live=[keep[i] for i in big(b) if abs(q[i]-w0[i])<0.05]
        if live==keep: break
        keep=live
    a,w=b,q
    res=max(abs(v-sum(p*sin(q*s) for p,q in zip(a,w))) for s,v in zip(t,y))/max(map(abs,y))
    return w0,w,a,res

def peaks(rows,col,top):
    """maximos de la transformada seno con ventana de hann por debajo de top (Eh): [(w, altura)]."""
    T=rows[-1][0]; data=[(r[0],r[col]*(0.5+0.5*cos(pi*r[0]/T))) for r in rows]
    f=lambda w:abs(sum(v*sin(w*s) for s,v in data))
    h=0.5*pi/T; grid=[0.08+i*h for i in range(int((top-0.08)/h)+1)]; s=[f(w) for w in grid]; out=[]
    for i in range(1,len(s)-1):
        if s[i]>s[i-1] and s[i]>=s[i+1] and s[i]>0.08*max(s):
            lo,hi=grid[i-1],grid[i+1]
            for _ in range(30):
                a,b=lo+(hi-lo)*0.382,lo+(hi-lo)*0.618
                if f(a)<f(b): lo=a
                else: hi=b
            out.append((0.5*(lo+hi),f(0.5*(lo+hi))))
    return out

bad=[]
def rep(name,v,ref,tol):
    ok=abs(v-ref)<=tol; print(f'{name} | {v:.6f} | {ref:.6f} | {v-ref:+.2e} | {"PASS" if ok else "FAIL"}',flush=True)
    if not ok: bad.append(name)
K=1.25e-4; MOLS=os.environ.get('AGAVE_MOLS','H2,H2O').split(',')
TIME=dict(z=200,x=40)   # x: un modo por espin y paso fino
DT=dict(z=(10,5),x=(5,2.5))   # pasos para richardson; x necesita el paso fino
with ThreadPoolExecutor(int(os.environ.get('AGAVE_WORKERS','2'))) as ex:
    tds={(m,sp):ex.submit(td,f'td_{m}_{sp}',g,n,sp,k) for m,g,n,k in (('H2',H2,1,1000),('H2O',u.H2O,5,16)) if m in MOLS for sp in ('TRIPLET','SINGLET')}
    R={}; vec=lambda ax,k:[k if c==ax else 0 for c in 'xyz']
    for ax in 'zx' if 'H2' in MOLS else '':
        for sb in (-1,1):
            for k,dt in ((K,DT[ax][0]),(K,DT[ax][1]),(K/2,DT[ax][0])):
                R['H2',ax,sb,k,dt]=ex.submit(rt,f'h2_{ax}{sb}_{k}_{dt}',H2,1,vec(ax,k),sb,dt,TIME[ax])
    # h2o: un solo paso de 10 as por costo; singlete solo en z como control
    for ax,sb in (('x',-1),('y',-1),('z',-1),('z',1)) if 'H2O' in MOLS else ():
        R['H2O',ax,sb]=ex.submit(rt,f'h2o_{ax}{sb}',u.H2O,5,vec(ax,K),sb,10,200)
    print('caso | RT | TD-DFT | dif | resultado',flush=True)
    for ax in 'zx' if 'H2' in MOLS else '':
        for sb,sp,col in ((-1,'TRIPLET',4),(1,'SINGLET',1)):
            roots=tds['H2',sp].result(); c=col+'xyz'.index(ax); d1,d2=DT[ax]; F={}
            for tag,k,dt in (('grueso',K,d1),('fino',K,d2),('medio',K/2,d1)):
                w0,w,amp,res=fit(R['H2',ax,sb,k,dt].result(),c,roots); F[tag]=dict(zip(w0,w))
                print(f'H2 {sp} {ax} {tag}: residuo relativo {res:.1e}, raiz>w {" ".join("%.6f>%.6f"%x for x in F[tag].items())}, amplitud/kappa {" ".join("%.4f"%(x/k) for x in amp)}',flush=True)
            # se comparan por raiz: los tres ajustes han de ver los mismos modos
            if not set(F['grueso'])==set(F['fino'])==set(F['medio']):
                print(f'H2 {sp} {ax}: modos distintos segun paso o kappa | FAIL',flush=True); bad.append(f'modos {sp} {ax}'); continue
            for r,p in F['grueso'].items():
                q=F['fino'][r]
                rep(f'H2 {sp} {ax} {r:.4f}: w(kappa/2) contra w(kappa)',F['medio'][r],p,2e-5)
                rep(f'H2 {sp} {ax} {r:.4f} (Eh), paso cero',q+(q-p)/3,r,2e-4)
    for ax in 'xyz':
        for sb,sp,col in ((-1,'TRIPLET',4),(1,'SINGLET',1)):
            if ('H2O',ax,sb) not in R: continue
            roots=tds['H2O',sp].result(); rows=R['H2O',ax,sb].result(); c=col+'xyz'.index(ax)
            found=peaks(rows,c,min(roots[-1]-0.03,0.9))
            assert found,(ax,sp)
            for w,h in found:
                near=min(roots,key=lambda x:abs(x-w))
                rep(f'H2O {sp} pico {ax} (Eh), raiz {roots.index(near)+1}',w,near,3e-3)
assert not bad,bad
print('TD-DFT triplete: PASS')
