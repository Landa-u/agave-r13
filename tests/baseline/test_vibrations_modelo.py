#!/usr/bin/env python3
"""Vibraciones (src/Vibrations.cpp) con Hessianos modelo de resortes, sin SCF: frecuencias analiticas, proyector de
traslaciones y rotaciones (lineal 5, no lineal 6), imaginarias negativas, ZPE, invariancia ante rotar, atomos fijos."""
import math,os,subprocess,sys
sys.path.insert(0,os.path.dirname(__file__))
import freq_util as u
V=u.build('vib_run')
EH,A0,AMU,C=4.3597447222071e-18,0.529177210903e-10,1.66053906660e-27,2.99792458e10
def cm(lam): return (1 if lam>=0 else -1)*math.sqrt(abs(lam)*EH/(A0*A0*AMU))/(2*math.pi*C)
M={1:1.007940,6:12.011000,7:14.006740,8:15.999400}   # ELEMENT_MASS de src/Element.cpp
B=1.8897261349309467
def spring_hessian(x,bonds):
    """H = sum k u u^T por enlace (u unitario), en el punto estacionario del potencial 1/2 k (r-r0)^2."""
    n=3*len(x)//3; N=len(x); H=[[0.0]*(3*N) for _ in range(3*N)]
    for a,b,k in bonds:
        d=[x[a][i]-x[b][i] for i in range(3)]; r=math.sqrt(sum(t*t for t in d)); uu=[t/r for t in d]
        for i in range(3):
            for j in range(3):
                v=k*uu[i]*uu[j]
                H[3*a+i][3*a+j]+=v; H[3*b+i][3*b+j]+=v; H[3*a+i][3*b+j]-=v; H[3*b+i][3*a+j]-=v
    return H
def run(z,x,H,fixed=(),dmu=None):
    s=f'{len(z)}\n'+''.join(f'{z[a]} {x[a][0]} {x[a][1]} {x[a][2]}\n' for a in range(len(z)))+f'{len(fixed)} '+' '.join(map(str,fixed))+'\n'+'\n'.join(' '.join(f'{v:.17g}' for v in row) for row in H)+'\n'+('' if dmu is None else '\n'.join(' '.join(f'{v:.17g}' for v in r) for r in dmu)+'\n')
    p=subprocess.run([str(V)],input=s,text=True,capture_output=True); assert p.returncode==0,p.stdout+p.stderr
    d=u.parse(p.stdout); return d
def rot(R,x): return [[sum(R[i][j]*a[j] for j in range(3)) for i in range(3)] for a in x]
def rotH(R,H):
    N=len(H)//3; out=[[0.0]*len(H) for _ in H]
    for a in range(N):
        for b in range(N):
            for i in range(3):
                for j in range(3):
                    out[3*a+i][3*b+j]=sum(R[i][k]*H[3*a+k][3*b+l]*R[j][l] for k in range(3) for l in range(3))
    return out
def R_axis(ax,th):
    n=math.sqrt(sum(t*t for t in ax)); x,y,z=[t/n for t in ax]; c,s=math.cos(th),math.sin(th)
    return [[c+x*x*(1-c),x*y*(1-c)-z*s,x*z*(1-c)+y*s],[y*x*(1-c)+z*s,c+y*y*(1-c),y*z*(1-c)-x*s],[z*x*(1-c)-y*s,z*y*(1-c)+x*s,c+z*z*(1-c)]]
rows=[]
def rep(name,v,ref,tol,unit='cm-1'):
    ok=abs(v-ref)<=tol; rows.append((name,v,ref,v-ref,ok)); print(f'{name} | {v:.6f} | {ref:.6f} | {v-ref:+.2e} | {"PASS" if ok else "FAIL"}',flush=True); assert ok,name
print('prueba | valor AGAVE | referencia | diferencia | resultado')
# H2 lineal, eje inclinado: omega = sqrt(k/mu)
k=0.37; ax=[0.3,-0.5,0.81]; nn=math.sqrt(sum(t*t for t in ax)); r=1.4
x=[[0,0,0],[r*ax[i]/nn for i in range(3)]]
d=run([1,1],x,spring_hessian(x,[(0,1,k)]))
rep('H2 modelo: NTR (lineal)',d['NTR'],5,0)
rep('H2 modelo: omega',d['W'][0],cm(k/(M[1]/2)),1e-6)
rep('H2 modelo: autovalores nulos tras proyeccion',sum(1 for e in d['PE'] if abs(e)<1e-12),5,0)
# ABA angular, solo resortes de enlace: lambda_s,a = k(1/mH + (1 -+ ... ) cos)/mO
th=math.radians(104.5); r=1.8
x=[[0,0,0],[0,r*math.sin(th/2),r*math.cos(th/2)],[0,-r*math.sin(th/2),r*math.cos(th/2)]]
d=run([8,1,1],x,spring_hessian(x,[(0,1,k),(0,2,k)]))
ls=k*(1/M[1]+(1+math.cos(th))/M[8]); la=k*(1/M[1]+(1-math.cos(th))/M[8])
rep('H2O modelo: NTR (no lineal)',d['NTR'],6,0)
w=sorted(d['W']); rep('H2O modelo: modo de flexion (sin resorte)',w[0],0.0,1e-3)
rep('H2O modelo: estiramiento simetrico',w[1] if cm(ls)<cm(la) else w[2],min(cm(ls),cm(la)),1e-6)
rep('H2O modelo: estiramiento antisimetrico',w[2] if cm(ls)<cm(la) else w[1],max(cm(ls),cm(la)),1e-6)
rep('H2O modelo: autovalores nulos tras proyeccion',sum(1 for e in d['PE'] if abs(e)<1e-12),7,0)
zpe=0.5*(cm(ls)+cm(la))/219474.6313632
rep('H2O modelo: ZPE (Eh)',d['ZPE'],zpe,1e-9)   # el modo de flexion nulo aporta <1e-9
# invariancia ante rotar geometria y Hessiano
Rm=R_axis([1,2,-0.7],1.234); xr=rot(Rm,x); Hr=rotH(Rm,spring_hessian(x,[(0,1,k),(0,2,k)]))
dr=run([8,1,1],xr,Hr); dd=max(abs(a-b) for a,b in zip(sorted(dr['W']),w))
rep('H2O modelo rotado: max |dw|',dd,0.0,1e-4)   # el modo nulo: sqrt del ruido 1e-17 del autovalor
# CO2 lineal, estiramientos: sim = k/mO, asim = k(1/mO+2/mC); dos modos de flexion nulos
x=[[0,0,-2.2],[0,0,0],[0,0,2.2]]
d=run([8,6,8],x,spring_hessian(x,[(0,1,k),(1,2,k)]))
w=sorted(d['W'])
rep('CO2 modelo: NTR (lineal)',d['NTR'],5,0)
rep('CO2 modelo: modos 3N-5',len(w),4,0)
rep('CO2 modelo: flexiones nulas',max(abs(w[0]),abs(w[1])),0.0,1e-3)
rep('CO2 modelo: simetrico',w[2],cm(k/M[8]),1e-6)
rep('CO2 modelo: asimetrico',w[3],cm(k*(1/M[8]+2/M[6])),1e-6)
# imaginaria: resorte negativo, signo y ZPE sin ella
x=[[0,0,0],[0,0,1.4]]
d=run([1,1],x,spring_hessian(x,[(0,1,-0.2)]))
rep('H2 k<0: frecuencia imaginaria (negativa)',d['W'][0],cm(-0.2/(M[1]/2)),1e-6)
rep('H2 k<0: imaginarias',d['NIMAG'],1,0); rep('H2 k<0: ZPE (solo reales)',d['ZPE'],0.0,0)
# atomo fijo: el otro oscila contra pared, sin proyeccion
d=run([1,1],x,spring_hessian(x,[(0,1,k)]),fixed=(1,))
rep('H2 con atomo 1 fijo: NTR',d['NTR'],0,0)
rep('H2 con atomo 1 fijo: omega',max(d['W']),cm(k/M[1]),1e-6)
rep('H2 con atomo 1 fijo: 3N modos (deMon de2fixed)',len(d['W']),6,0)
# 3 del fijo (~0.5 cm-1 por el 1e-8) + 2 transversales del libre sin resorte
rep('H2 con atomo 1 fijo: modos < 1 cm-1',sum(1 for w in d['W'] if abs(w)<1.0),5,0)
rep('H2 con atomo 1 fijo: ZPE solo del libre',d['ZPE'],0.5*cm(k/M[1])/219474.6313632,1e-9)
# atomo solitario
d=run([8],[[0,0,0]],[[0.0]*3 for _ in range(3)]); rep('atomo: NTR',d['NTR'],3,0); rep('atomo: modos',len(d['W']),0,0)
# IR: diatomico con cargas +-q (mu_z = q(z1-z0)): A = 974.8802 q^2/mu_red km/mol; q en u.a.
q=0.4; x=[[0,0,0],[0,0,1.4]]; dm=[[0,0,0],[0,0,0],[0,0,-q],[0,0,0],[0,0,0],[0,0,q]]   # fila = coordenada (x0,y0,z0,x1,y1,z1)
d=run([1,1],x,spring_hessian(x,[(0,1,k)]),dmu=dm)
rep('H2 cargas: IR km/mol',d['IR'][0],974.8802*q*q/(M[1]/2),1e-4,'km/mol')
d=run([1,1],x,spring_hessian(x,[(0,1,k)]),dmu=[[0.0]*3 for _ in range(6)])
rep('H2 sin dipolo: IR nula',d['IR'][0],0.0,1e-12,'km/mol')
# espectro: area = suma de intensidades (cola lorentziana fuera de +-2e4 cm-1: ~1e-3 relativo); pico = 2A/(pi FWHM) en omega
A=974.8802*q*q/(M[1]/2)
d=run([1,1],x,spring_hessian(x,[(0,1,k)]),dmu=dm)
rep('espectro: area/suma de IR',d['SPAREA']/A,1.0,2e-3,'')
rep('espectro: altura del pico 2A/(pi*FWHM)',d['SPMAX'],2*A/(math.pi*20.0),2e-3*A,'km/mol/cm-1')
rep('espectro: pico en la frecuencia',d['SPAT'],d['W'][0],0.2)
print('test_vibrations_modelo: PASS')
