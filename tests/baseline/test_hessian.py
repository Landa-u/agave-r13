#!/usr/bin/env python3
"""Hessiano nuclear (src/Hessian.cpp): diferencias finitas centrales del gradiente analitico, paso 0.005 A.
(a) H2: k contra la segunda derivada de E(r) (siete puntos) | (b) H2O: simetria y reglas de suma
(c) H2O: H del gradiente contra H de la energia | (d) claves FREQUENCY, FREQ_STEP, FREQ_FIX por agave_batch."""
import math,os,subprocess,sys
sys.path.insert(0,os.path.dirname(__file__))
import freq_util as u
D=u.build('hessian_run')
H2=[('H',0,0,0),('H',0,0,0.74)]
# O en el origen, geometria de deMon (DZVP, optimizada con su auxiliar)
r,t=0.976893645,0.5*105.248099*math.pi/180
H2O=[('O',0,0,0),('H',0,r*math.sin(t),r*math.cos(t)),('H',0,-r*math.sin(t),r*math.cos(t))]
SCF='TOLERANCE 1e-10\nMAX_CYCLES 200\n'
H2HF='BASIS ELECTRON REGRESSION-S\nGAS ELECTRON ALPHA 1\nGAS ELECTRON BETA 1\nSCF Hartree-Fock\n'+SCF
# (a) H2: HF (4 centros, sin rejilla) y ADFT local
a1=u.job('h2_hf',H2,u.MP2B,H2HF)
a2=u.job('h2_adft',H2,u.MCB,'BASIS ELECTRON MINIMAL-MC-MP2\nAUX_BASIS GENERATED\nGRID 75x302\nGAS ELECTRON ALPHA 1\nGAS ELECTRON BETA 1\nSCF Dirac-VWN\nTOLERANCE 1e-9\nMAX_CYCLES 200\n')
# (b) H2O ADFT y HF en DZVP
b1=u.job('h2o_adft',H2O,u.ADPTB,'BASIS ELECTRON DZVP\nAUX_BASIS GENERATED\nGRID 75x302\nGAS ELECTRON ALPHA 5\nGAS ELECTRON BETA 5\nSCF Dirac-VWN\nTOLERANCE 1e-8\nMAX_CYCLES 200\n')
b2=u.job('h2o_hf',H2O,u.ADPTB,'BASIS ELECTRON DZVP\nGAS ELECTRON ALPHA 5\nGAS ELECTRON BETA 5\nSCF Hartree-Fock\nTOLERANCE 1e-10\nMAX_CYCLES 200\n')
# (c) H2O HF: pares dentro del plano (y,z de cada atomo) y entre las x (fuera del plano); los cruzados son cero por simetria
INP=[1,2,4,5,7,8]; OUT=[0,3,6]
pairs=[f'{i}-{j}' for g in (INP,OUT) for a_,i in enumerate(g) for j in g[a_:]]
chunk=[','.join(pairs[k::4]) for k in range(4)]
fs=[(u.driver,D,a1,'0.005','-','0','all',0.05,5),(u.driver,D,a2,'0.005','-','0','all',0.03,5),(u.driver,D,b1),
    (u.driver,D,b2,'0.005','-','0.01',chunk[0])]+[(u.driver,D,b2,'0.005','-','0.01',c,None,5,2400,True) for c in chunk[1:]]
r1,r2,rb1,rc0,rc1,rc2,rc3=u.par(fs,7)

print('prueba | valor AGAVE | referencia | diferencia | resultado')
# (a) HF: error de truncacion del gradiente O(h2), h=0.0095 bohr. ADFT: la energia tiene ruido ~1e-7 Eh (rejilla y auxiliar);
# la segunda derivada de 7 puntos con espaciado 0.03 bohr amplifica 6/h2: 7e-4 Eh/bohr2 (0.2 %), mas truncacion: 6e-3 relativo
for name,res,tol,hs in (('H2 HF',r1,5e-4,0.05),('H2 ADFT',r2,6e-3,0.03)):
    k=u.second(res['SC'],hs); kh=res['H'][5,5]
    rel=abs(kh-k)/k
    print(f'(a) k {name} (Eh/bohr2) | {kh:.6f} | {k:.6f} (ajuste E(r)) | {rel:.1e} rel | {"PASS" if rel<tol else "FAIL"}')
    assert rel<tol,(name,kh,k)
    # traslacion: H22=H55=-H25; el eje es z y la rejilla angular rompe la simetria en 1e-5
    assert abs(res['H'][2,2]-kh)<1e-3*kh and abs(res['H'][2,5]+kh)<1e-3*kh,(name,'H22/H25 vs H55')
    assert max(abs(res['H'][i,j]) for i in range(6) for j in range(6) if (i%3==2)!=(j%3==2))<(1e-6 if 'HF' in name else 1e-4),'acople z-xy'
# (b) FD de gradientes con SCF a 1e-8/1e-10: ruido del gradiente ~3e-6 entre 2h=0.019 bohr da ~2e-4
for name,res,tas,tsr in (('H2O HF',rc0,5e-4,1e-4),('H2O ADFT',rb1,5e-4,3e-4)):
    asy=res['ASYM']; sr=u.sumrule(res['H'],9)
    print(f'(b) {name}: max|Hij-Hji| antes de simetrizar | {asy:.2e} | 0 | {asy:.2e} | {"PASS" if asy<tas else "FAIL"}')
    print(f'(b) {name}: max suma_j Hij | {sr:.2e} | 0 | {sr:.2e} | {"PASS" if sr<tsr else "FAIL"}')
    assert asy<tas and sr<tsr,(name,asy,sr)
# (c) energia: truncacion h2/6 f4 ~ 5e-5 con h=0.01 bohr; ruido SCF 1e-10/(4h2) ~ 1e-6
HE={}; [HE.update(x['HE']) for x in (rc0,rc1,rc2,rc3)]
assert len(HE)==len(pairs),len(HE)
zero=max(abs(rc0['H'][i,j]) for i in INP for j in OUT)
assert zero<1e-4,zero   # simetria del plano molecular
dev=max(abs(HE[k]-rc0['H'][k]) for k in HE)
w=max(HE,key=lambda k:abs(HE[k]-rc0['H'][k]))
print(f'(c) H2O HF: max|H(E)-H(grad)| (Eh/bohr2) | {dev:.2e} | 0 | {dev:.2e} en {w} | {"PASS" if dev<2e-4 else "FAIL"}')
assert dev<2e-4,(dev,w)
# (d) claves de entrada con agave_batch
def batch(w,extra):
    (w/'job.inp').write_text((w/'job.inp').read_text().replace('OUTPUT result',extra+'OUTPUT result'))
    p=subprocess.run([str(u.EXE),'job.inp'],cwd=w,env=dict(os.environ,OMP_NUM_THREADS='1',AGAVE_BASIS=str(w/'BASIS'),AGAVE_LANG='en'),text=True,capture_output=True,timeout=900)
    return p.stdout+p.stderr
def csv(p): return [[float(v) for v in l.split(',')] for l in open(p)]
w=u.job('keys',H2,u.MP2B,H2HF)
out=batch(w,'FREQUENCY ON\nFREQ_STEP 0.005\nFREQ_MAX_FORCE 1\n')
assert 'HESSIAN: COMPLETED' in out,out[-800:]
M=csv(w/'result_hessian.csv')
dk=max(abs(M[i][j]-r1['H'][i,j]) for i in range(6) for j in range(6))
print(f'(d) FREQUENCY ON: result_hessian.csv contra driver | {dk:.1e} | 0 | {dk:.1e} | {"PASS" if dk<1e-7 else "FAIL"}'); assert dk<1e-7
w=u.job('fix',H2,u.MP2B,H2HF)
out=batch(w,'FREQUENCY ON\nFREQ_FIX 1\nFREQ_MAX_FORCE 1\n')
assert 'HESSIAN: COMPLETED' in out,out[-800:]
M=csv(w/'result_hessian.csv'); fz=max(abs(M[i][j]) for i in range(6) for j in range(6) if i<3 or j<3)
print(f'(d) FREQ_FIX 1: filas y columnas del atomo 1 | {fz:.1e} | 0 | {fz:.1e} | {"PASS" if fz==0 else "FAIL"}')
assert fz==0 and abs(M[5][5]-r1['H'][5,5])<1e-6,(fz,M[5][5])
w=u.job('off',H2,u.MP2B,H2HF)
out=batch(w,'FREQUENCY OFF\n'); assert 'HESSIAN' not in out and not (w/'result_hessian.csv').exists()
w=u.job('bad',H2,u.MP2B,H2HF)
out=batch(w,'FREQ_STEP -1\n'); assert 'FREQ_STEP must be' in out,out[-300:]
w=u.job('far',H2,u.MP2B,H2HF)
out=batch(w,'FREQUENCY ON\nFREQ_FIX 7\nFREQ_MAX_FORCE 1\n'); assert 'HESSIAN: FAILED' in out and 'out of range' in out,out[-300:]
# punto no estacionario: rechazado antes de las 6N evaluaciones; FREQ_RETRY sin OPT no lo arregla; claves invalidas
w=u.job('ns',H2,u.MP2B,H2HF)
out=batch(w,'FREQUENCY ON\n'); assert 'not stationary, max force' in out and 'HESSIAN: FAILED failure=not_stationary' in out and not (w/'result_hessian.csv').exists(),out[-500:]
w=u.job('ns2',H2,u.MP2B,H2HF)
out=batch(w,'FREQUENCY ON\nFREQ_RETRY 1\nOPT ON\nOPT_MAX_CYCLES 1\n'); assert 'attempt 0 of 1' in out and 'attempt 1 of 1' in out and 'HESSIAN: FAILED failure=not_stationary' in out,out[-700:]
w=u.job('ns3',H2,u.MP2B,H2HF)
out=batch(w,'FREQUENCY ON\nFREQ_RETRY 8\nOPT ON\nOPT_MAX_CYCLES 3\n'); assert 'not stationary' in out and 'HESSIAN: COMPLETED' in out,out[-900:]
for bad in ('FREQ_RETRY -1','FREQ_RETRY 99','FREQ_MAX_FORCE 0','THERMO_T 0','THERMO_P -1','THERMO_SIGMA 99','THERMO_TSTEP 0','THERMO_OMEGA0 -5','THERMO MAYBE'):
    w=u.job('bk'+bad.replace(' ','_'),H2,u.MP2B,H2HF); assert 'INPUT ERROR' in batch(w,bad+'\n'),bad
w=u.job('ds',H2,u.MP2B,'FREQUENCY ON\nFREQ_STEP 0.01\nFREQ_FIX 2,1\n')
ds=subprocess.run([str(u.EXE),'job.inp','--dump-state'],cwd=w,env=dict(os.environ,AGAVE_BASIS=str(w/'BASIS')),text=True,capture_output=True).stdout
assert 'freq = ON 0.01 2,1' in ds,ds[-400:]
print('(d) punto no estacionario rechazado, reintento de OPT y claves FREQ_RETRY/FREQ_MAX_FORCE: PASS')
print('(d) FREQUENCY OFF sin salida, FREQ_STEP negativo rechazado, FREQ_FIX fuera de rango informado, estado leido: PASS')
print('test_hessian: PASS')
