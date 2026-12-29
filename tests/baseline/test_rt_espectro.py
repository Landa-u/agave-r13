#!/usr/bin/env python3
"""Espectro de Telemetry -> RT (src/GuiRtResults.h, sin tocarlo) alimentado con la serie rtadft del batch.
H2 y H2O, DZVP, Dirac-VWN. (a) S(w) reproduce (2w/pi k) int dmu sin(wt) exp(-gt) dt
(b) picos de la GUI contra la serie (ajuste sin redondeo) y contra TD-DFT  (c) signo, unidades y regla de suma. Horas. Con dt de 5-10 as falla: la gui no corrige el medio paso del pulso."""
import sys;sys.path.insert(0,__import__('os').path.dirname(__file__))
import csv,os,re,shlex,subprocess
from concurrent.futures import ThreadPoolExecutor
from math import sin,cos,exp,pi
from pathlib import Path
import adpt_util as u
_run=subprocess.run   # rt de h2o pasa de los 1500 s de adpt_util
subprocess.run=lambda *a,**k:_run(*a,**{**k,'timeout':20000})
ROOT=u.ROOT; W=Path(u.tmp('agave-espectro-')); H2=u.diatomic('H','H',0.7414)
TIGHT='RESIDUAL_TOLERANCE 1e-8\nDENSITY_TOLERANCE 1e-8\n'; AS=24.188843265857; EV=27.211386245988
q=lambda k:subprocess.check_output(['qmake','-query',k],text=True).strip()
INC=q('QT_INSTALL_HEADERS')
cmd=['g++','-std=gnu++11','-O2','-fPIC','-I',str(ROOT/'src'),'-I',INC]+[f'-I{INC}/Qt{m}' for m in ('Core','Gui','Widgets')]+[str(ROOT/'tests/baseline/rt_spectrum_run.cpp'),str(ROOT/'src/Theme.cpp'),'-L',q('QT_INSTALL_LIBS'),'-lQt5Widgets','-lQt5Gui','-lQt5Core','-o',str(W/'spec')]
for attempt in range(3):
    p=subprocess.run(cmd,text=True,capture_output=True)
    if p.returncode==0: break
assert p.returncode==0,p.stderr[-2000:]

def job(tag,geom,n,extra):
    _,out=u.run(tag,geom,'DZVP','Dirac-VWN','R',n,n,str(W),adpt=TIGHT+extra)
    return out
def td(tag,geom,n):
    out=job(tag,geom,n,'TDDFT ON\nTD_TOLERANCE 1e-7\nTD_NSTATES 1000\n')
    assert 'TDDFT POSTPROCESS: COMPLETED' in out,(tag,out[-1500:])
    return list(csv.DictReader(open(W/tag/'res_tddft_states.csv')))
def rt(tag,geom,n,axis,kappa,dt,steps):
    E0=kappa/(dt/AS); F=' '.join('%.10g'%(E0 if c==axis else 0) for c in 'xyz')
    out=job(tag,geom,n,f'RTADFT ON\nRT_STEPS {steps}\nRT_TIMESTEP_AS {dt}\nRT_FIELD KICK {F}\nRT_ENERGY_TOLERANCE 1e-9\n')
    assert 'RT-ADFT STATUS: COMPLETED' in out,(tag,out[-800:])
    L=(W/tag/'res.agvchk').read_text(errors='replace').splitlines()
    r=[dict(zip(l.split(','),map(float,v.split(',')))) for l,v in zip(L,L[1:]) if l.startswith('step,time_au,')]
    assert len(r)==steps
    return r,E0
def gui(tag,rows,dt,axis,E0,gamma):
    f=W/f'{tag}.txt'; f.write_text(''.join('%.12f %.16e %.16e %.16e\n'%(r['time_as'],r['delta_dipole_x'],r['delta_dipole_y'],r['delta_dipole_z']) for r in rows))
    p=subprocess.run([str(W/'spec'),str(f),str(dt)]+['%.12g'%(E0 if c==axis else 0) for c in 'xyz']+[str(gamma)],env=dict(os.environ,QT_QPA_PLATFORM='offscreen',AGAVE_LANG='en',LC_ALL='C.UTF-8'),text=True,capture_output=True,timeout=3600)
    assert p.returncode==0,p.stderr[-800:]
    s=[tuple(map(float,l.split()[1:])) for l in p.stdout.splitlines() if l.startswith('S ')]
    label=p.stdout[p.stdout.index('Peaks'):].strip()
    pk=[(float(a),float(b)) for a,b in re.findall(r'^(\S+) eV \(\S+ Eh\), intensity (\S+)',label,re.M)]
    return s,pk,label

# ajuste de frecuencias, el mismo de test_rt_adft
src=(Path(__file__).parent/'test_rt_adft.py').read_text()
exec(src[src.index('def solve'):src.index('bad=[]')])
bad=[]
def rep(name,v,ref,tol):
    ok=abs(v-ref)<=tol; print(f'{name} | {v:.6g} | {ref:.6g} | {v-ref:+.2e} | {"PASS" if ok else "FAIL"}',flush=True)
    if not ok: bad.append(name)
# sistema: geometria, n, eje, kappa, dt (as), pasos; T ~ 200-290 au con gamma 0.036: exp(-gT)<1e-3 (dt grande por costo)
CASES={'h2_z':(H2,1,'z',5e-4,5,1400),'h2_x':(H2,1,'x',5e-4,5,1400),'h2o_z':(u.H2O,5,'z',5e-4,10,484),
       'h2o_x':(u.H2O,5,'x',5e-4,10,484),'h2_z_neg':(H2,1,'z',-5e-4,10,60),'h2_z_fabrica':(H2,1,'z',5e-4,0.1,100)}
G=0.036
with ThreadPoolExecutor(int(os.environ.get('AGAVE_WORKERS','2'))) as ex:
    T={k:ex.submit(td,'td_'+k,g,n) for k,g,n in (('h2',H2,1),('h2o',u.H2O,5))}
    R={k:ex.submit(rt,k,*a) for k,a in CASES.items()}
    T={k:f.result() for k,f in T.items()}; R={k:f.result() for k,f in R.items()}
print('caso | valor | ref | dif | resultado',flush=True)
for tag,(geom,n,ax,kappa,dt,steps) in CASES.items():
    rows,E0=R[tag]; s,pk,label=gui(tag,rows,dt,ax,E0,G); print(f'--- {tag}: T={rows[-1]["time_au"]:.1f} au\n{label}')
    h=dt/AS
    # (a) la curva contra la formula escrita aparte, en 5 puntos
    for ev,v in s[::97][:6]:
        om=ev/EV; ref=2*om/(pi*kappa)*h*sum((0.5 if i+1==len(rows) else 1)*r['delta_dipole_'+ax]*sin(om*r['time_au'])*exp(-G*r['time_au']) for i,r in enumerate(rows))
        rep(f'{tag}: S({ev:.1f} eV)',v,ref,1e-6*max(1,abs(ref)))
    if tag=='h2_z_neg' or tag=='h2_z_fabrica':
        rep(f'{tag}: signo de S en su maximo',1.0 if max(s,key=lambda q:abs(q[1]))[1]>0 else -1.0,1.0,0)
        continue
    st=T[tag.split('_')[0]]; top=s[-1][0]
    lines=[(float(x['E_Eh']),2*float(x['E_Eh'])*float(x['d'+ax])**2) for x in st]   # f_aa
    lines=[(w,f) for w,f in lines if f>1e-4]
    # (b) picos contra las frecuencias ajustadas a la misma serie (h2) y el modelo de rayas con la misma gamma, para separar traslape de error
    model=lambda ev:sum(f*(ev/EV/w)*(G/pi)*(1/((ev/EV-w)**2+G*G)-1/((ev/EV+w)**2+G*G)) for w,f in lines)
    m=[(e,model(e)) for e,_ in s]
    mp=[m[i] for i in range(1,len(m)-1) if m[i][1]>m[i-1][1] and m[i][1]>=m[i+1][1]]
    if geom==H2:
        w0=(0.517,1.313,3.64) if ax=='z' else (1.507,)
        w=response(rows,ax,E0,w0)[0]
        print('  ajuste de la serie (eV):',' '.join('%.3f'%(x*EV) for x in w))
        for x in w:
            if x*EV<top: rep(f'{tag}: pico GUI contra la serie, {x*EV:.2f} eV',min((e for e,_ in pk),key=lambda e:abs(e-x*EV),default=0),x*EV,0.2)
    for e,hgt in pk:
        near=min(mp,key=lambda q:abs(q[0]-e)); td1=min(lines,key=lambda q:abs(q[0]*EV-e))
        print(f'  pico {e:5.1f} eV: TD-DFT ensanchado {near[0]:5.1f} eV; raya TD-DFT mas cercana {td1[0]*EV:8.3f} eV (f_aa {td1[1]:.4f})')
        rep(f'{tag}: pico {e:.1f} eV contra TD-DFT ensanchado con la misma gamma',e,near[0],0.2+1e-9)
        rep(f'{tag}: altura del pico {e:.1f} eV (por Eh)',hgt,near[1],0.05*near[1])
    # (c) regla de suma en la ventana de la grafica: int S dw(Eh)
    area=sum(v for _,v in s)*0.1/EV
    exact=sum(model(0.1*i) for i in range(1,int(top*10)+1))*0.1/EV
    slope=(rows[0]['delta_dipole_'+ax])/(kappa*h)
    print(f'  int S dE(eV)={area*EV:.4f}  int S dw(Eh)={area:.4f}  modelo {exact:.4f}  suma f_aa TD: <{top:.0f} eV {sum(f for w,f in lines if w*EV<top):.4f}, todas {sum(f for w,f in lines):.4f}  dmu(dt)/(k dt)={slope:.4f}  electrones {2*n}')
    rep(f'{tag}: int S dw(Eh) contra modelo TD-DFT',area,exact,0.03*abs(exact))
    # el pulso dura un paso: modo n con amplitud k(f/w)sinc(wh/2) y fase w(t-h/2)
    sinc=lambda w:sin(w*h/2)/(w*h/2)
    rep(f'{tag}: dmu(h)/(k h) contra las raices',slope,sum(f*sinc(w)*sin(w*h/2)/(w*h) for w,f in lines),0.02*abs(slope))
    # diagnostico (no es la conducta de la gui): la misma gui con t-h/2 separa el desfase del resto
    s2,pk2,_=gui(tag+'_medio',[dict(r,time_as=r['time_as']-dt/2) for r in rows],dt,ax,E0,G)
    model2=lambda ev:sum(f*sinc(w)*(ev/EV/w)*(G/pi)*(1/((ev/EV-w)**2+G*G)-1/((ev/EV+w)**2+G*G)) for w,f in lines)
    area2=sum(v for _,v in s2)*0.1/EV; exact2=sum(model2(0.1*i) for i in range(1,int(top*10)+1))*0.1/EV
    print(f'  diagnostico t-h/2: int S dw {area2:.4f} modelo {exact2:.4f}; picos (eV, altura/modelo-1): '+', '.join(f'{e:.1f} {v/model2(e)-1:+.1%}' for e,v in pk2)+f'; minimo de S {min(v for _,v in s):.3f} -> {min(v for _,v in s2):.3f}')

# (d) la GUI real: mismo calculo en GUI y batch (.inp guardado) da el mismo texto de picos
sys.path.insert(0,str(ROOT/'tests/gui'))
import recorrido_lib as L
crit=lambda k,v:{'do':'set','target':'Crit_'+k,'value':v}
r=L.Run('dft',[crit('RT_TIMESTEP_AS','2.5'),crit('RT_STEPS','60'),{'do':'set','target':'RtField','value':'KICK'},{'do':'set','target':'RtKappa','value':'0.001'},{'do':'set','target':'RtAxis','value':'z'},
 {'do':'click','target':'RtSetup'},{'do':'click','target':'RtStart'},{'do':'waitfor','target':'RtRunStatus','contains':'Finished','timeout':1200000},{'do':'dump','file':'{W}/a.json'},{'do':'save','file':'{W}/saved.inp'}],timeout=1800)
assert not r.failed(),r.failed()
shown=r.widget('RtPeaks','a')['text']
b=subprocess.run([str(u.EXE),'saved.inp'],cwd=r.w,env=dict(os.environ,AGAVE_BASIS=str(r.w/'BASIS')),text=True,capture_output=True,timeout=1500)
assert 'RT-ADFT STATUS: COMPLETED' in b.stdout,b.stdout[-800:]
L2=(r.w/'res.agvchk').read_text(errors='replace').splitlines()
rows=[dict(zip(l.split(','),map(float,v.split(',')))) for l,v in zip(L2,L2[1:]) if l.startswith('step,time_au,')]
E0=float(re.search(r'(?m)^RT_FIELD KICK 0 0 (\S+)',(r.w/'saved.inp').read_text()).group(1))
label=gui('e2e',rows,2.5,'z',E0,G)[2]
print('GUI:\n'+shown+'\nbatch:\n'+label)
rep('GUI real contra serie del batch: mismo texto de picos',float(shown.split()==label.split()),1,0)
assert not bad,bad
print('espectro RT: PASS')
