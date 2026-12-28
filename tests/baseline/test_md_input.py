#!/usr/bin/env python3
"""MD desde la entrada batch: NVE de H2 conserva E (error ~dt^2), Nose-Hoover conserva su cantidad, D2 cambia la energia potencial,
el archivo de resultados no crece con los pasos, Berendsen y el reescalado llegan a la temperatura, reiniciar da la misma
trayectoria (NVE, Nose-Hoover, Berendsen, escalado), el arranque SCF desde el paso anterior no la cambia, y se rechazan MD+OPT, D3BJ sin parametros y gradiente incompleto (MP2)."""
import csv,os,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
EXE=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch/agave_batch').resolve()
BASIS=os.environ.get('AGAVE_BASIS') or str(ROOT.parents[1]/'Nagual/BASIS')
WORK=Path(tempfile.mkdtemp(prefix='agave-md-input-'))
def run(name,extra,files={}):
    w=WORK/name;w.mkdir();[shutil.copy(p,w/n) for n,p in files.items()]
    (w/'m.xyz').write_text('2\nh2\nH 0 0 0\nH 0 0 0.9\n')
    (w/'job.inp').write_text(f'GEOMETRY XYZ m.xyz\nBASIS ELECTRON DZVP\nQUANTUM_HYDROGENS NONE\nGAS ELECTRON ALPHA 1\nGAS ELECTRON BETA 1\nSCF Hartree-Fock\nREFERENCE R\nTOLERANCE 1e-11\nRESIDUAL_TOLERANCE 1e-9\nDENSITY_TOLERANCE 1e-9\nMAX_CYCLES 200\n{extra}\nOUTPUT res\nEND\n')
    r=subprocess.run([str(EXE),'job.inp'],cwd=w,env=dict(os.environ,OMP_NUM_THREADS='1',AGAVE_BASIS=BASIS),text=True,capture_output=True,timeout=800)
    return w,r.stdout+r.stderr
def rows(w): return [{k:float(v) for k,v in r.items()} for r in csv.DictReader((w/'res_md_steps.csv').read_text().splitlines())]
def md(name,steps,dt,extra='',temp=300,files={}):
    w,out=run(name,f'MD ON\nMD_STEPS {steps}\nMD_TIMESTEP {dt}\nMD_TEMPERATURE {temp}\nMD_SEED 7\n{extra}',files)
    assert 'MD STATUS: COMPLETED' in out,out[-1500:]
    r=rows(w);assert len(r)==steps+1,len(r)
    return w,r
err=lambda r,k='total_Eh': max(abs(x[k]-r[0][k]) for x in r)
w,a=md('nve_a',160,0.05,'MD_RDF H-H'); _,b=md('nve_b',80,0.1)
ratio=err(b)/err(a)
assert err(a)<5e-4 and 3.5<ratio<4.5,(err(a),err(b),ratio)
assert (w/'res_md_trajectory.xyz').read_text().count('time_fs=')==161 and (w/'res_md_statistics.csv').stat().st_size>0 and (w/'res_md_rdf.csv').stat().st_size>0
print(f'NVE: error de energia {err(a):.1e} Eh, {ratio:.2f} veces con el doble de paso; trayectoria, estadistica y g(r): PASS',flush=True)
_,c=md('nvt',100,0.05,'MD_THERMOSTAT NOSE_HOOVER')
assert err(c,'conserved_Eh')<5e-4 and err(c)>10*err(c,'conserved_Eh'),(err(c,'conserved_Eh'),err(c))
print(f"Nose-Hoover: conservada {err(c,'conserved_Eh'):.1e} Eh, E se mueve {err(c):.1e}: PASS",flush=True)
_,d=md('d2',2,0.05,'DISPERSION D2')
assert -1e-2<d[0]['potential_Eh']-a[0]['potential_Eh']<-1e-8,(d[0]['potential_Eh'],a[0]['potential_Eh'])
print(f"D2: {d[0]['potential_Eh']-a[0]['potential_Eh']:.2e} Eh en la energia potencial: PASS",flush=True)
_,d=md('d3bj',2,0.05,'DISPERSION D3BJ\nDISPERSION_S8 0.7875\nDISPERSION_A1 0.4289\nDISPERSION_A2 4.4407')
dd=d[0]['potential_Eh']-a[0]['potential_Eh']
assert abs(dd-(-1.820982784044e-04))<1e-10,dd   # s-dftd3 1.7.0, parametros de PBE, sin tres cuerpos
print(f"D3BJ: {dd:.10f} Eh, igual a s-dftd3: PASS",flush=True)
s,_=md('short',2,0.05); l,_=md('long',20,0.05)
n=lambda w:len((w/'res.certification.csv').read_text().splitlines())
c=lambda w:(w/'res.certification.csv').read_text().count('scf_cycles.total_energy')   # ciclos del ultimo SCF: cada uno agrega las mismas filas
por=sum(x.startswith('5,SCF,') for x in (s/'res.certification.csv').read_text().splitlines())
assert abs((n(l)-por*c(l))-(n(s)-por*c(s)))<=2 and c(l)<=c(s)+3,(n(s),n(l),c(s),c(l),por)
print(f'el archivo de certificacion no crece con los pasos ({n(s)} y {n(l)} filas): PASS',flush=True)
# reescalado completo cada paso: T exacta; berendsen: T/T0 se acerca a 1
_,e=md('scaling',5,0.05,'MD_THERMOSTAT SCALING')
assert all(abs(r['temperature_K']-300)<1e-6 for r in e[1:]),[r['temperature_K'] for r in e]
assert err(e,'conserved_Eh')<5e-4,err(e,'conserved_Eh')
_,i=md('interval',4,0.05,'MD_THERMOSTAT SCALING\nMD_SCALE_INTERVAL 2')
assert [abs(r['temperature_K']-300)<1e-6 for r in i[1:]]==[False,True,False,True],[r['temperature_K'] for r in i]
# mismo arranque, un paso: T1 = T_nve + dt/tau (T0 - T_nve)
(WORK/'v.txt').write_text('0 0 -2e-4\n0 0 2e-4\n')
_,h=md('hot_nve',1,0.05,'MD_VELOCITIES v.txt',files={'v.txt':WORK/'v.txt'})
_,bt=md('hot_beren',1,0.05,'MD_VELOCITIES v.txt\nMD_THERMOSTAT BERENDSEN\nMD_TAU 0.2',files={'v.txt':WORK/'v.txt'})
t=h[1]['temperature_K'];want=t+0.25*(300-t)
assert abs(bt[1]['temperature_K']-want)<1e-6*want and abs(bt[1]['conserved_Eh']-h[1]['conserved_Eh'])<1e-9,(bt[1],want)
print(f"escalado: T=300 K; Berendsen: {t:.1f} -> {bt[1]['temperature_K']:.1f} K con dt/tau=1/4: PASS",flush=True)
# N+M de una vez contra N y luego M
keys=('step','time_fs','temperature_K','potential_Eh','total_Eh','conserved_Eh','bath_heat_Eh')
def same(a,b,tol):
    for x,y in zip(a,b):
        for k in keys: assert abs(x[k]-y[k])<=tol*max(1,abs(x[k])),(k,x[k],y[k])
for name,extra in (('nve',''),('nhc','MD_THERMOSTAT NOSE_HOOVER'),('ber','MD_THERMOSTAT BERENDSEN\nMD_TAU 0.5'),('sca','MD_THERMOSTAT SCALING\nMD_SCALE_INTERVAL 3')):
    w,whole=md(name+'_whole',8,0.1,extra)
    p,_=md(name+'_first',4,0.1,extra)
    q,rest=md(name+'_rest',4,0.1,extra+'\nMD_RESTART r.txt',files={'r.txt':p/'res_md_restart.txt'})
    assert len(rest)==5
    same(whole[4:],rest,1e-9)
    a,b=((d/'res_md_restart.txt').read_text().split() for d in (w,q))
    assert len(a)==len(b) and all(u==v or abs(float(u)-float(v))<1e-9 for u,v in zip(a,b)),(a,b)
    print(f'reinicio {name}: 4+4 pasos iguales a 8: PASS',flush=True)
_,cold=md('cold',8,0.1); _,warm=md('warm',8,0.1,'MD_WARM_START ON')
same(cold,warm,1e-6)
print('arranque SCF desde el paso anterior: misma trayectoria: PASS',flush=True)
# res.energy.csv queda con el ultimo scf, no con la geometria 0
w,f=md('tables',3,0.5)
en=list(csv.DictReader(l for l in (w/'res.energy.csv').read_text().splitlines() if not l.startswith('model,')))
assert len({x['scf_run'] for x in en})==1 and abs(float(en[-1]['E_total_Eh'])-f[-1]['potential_Eh'])<1e-9<abs(f[-1]['potential_Eh']-f[0]['potential_Eh']),(en,f[-1])
print('res.energy.csv en la ultima geometria: PASS',flush=True)
for name,extra,text in (('equil','MD ON\nMD_STEPS 2\nMD_EQUILIBRATION 3','after the last step'),('seed','MD ON\nMD_SEED -1','non-negative integer'),('tau','MD ON\nMD_THERMOSTAT BERENDSEN\nMD_TAU 0.1','MD_TAU must not be smaller'),('norestart','MD ON\nMD_RESTART none.txt','bad MD restart'),('opt','MD ON\nOPT ON','cannot be combined'),('d3','MD ON\nDISPERSION D3BJ','needs DISPERSION_S8'),('mp2','MD ON\nMP2 ON','omits terms')):
    w,out=run(name,extra)
    assert text in out and 'MD STATUS: COMPLETED' not in out,(name,out[-1500:])
    print(f'{name}: rechazado con mensaje: PASS',flush=True)
