"""Ayudas comunes de las pruebas ADPT: corrida batch, geometrias y lectura de salidas."""
import os,re,shutil,subprocess,sys,tempfile
from concurrent.futures import ThreadPoolExecutor
from math import cos,sin,radians
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
EXE=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch/agave_batch').resolve()
LIB=Path(__file__).resolve().parent/'data/BASIS_ADPT'
HA=27.211386
def xyz(atoms): return f'{len(atoms)}\n\n'+'\n'.join(f'{a} {x:.6f} {y:.6f} {z:.6f}' for a,x,y,z in atoms)+'\n'
def bent(a,h,r,ang): t=radians(ang)/2; return xyz([(a,0,0,0),(h,0,r*sin(t),r*cos(t)),(h,0,-r*sin(t),r*cos(t))])
def diatomic(a,b,r): return xyz([(a,0,0,0),(b,0,0,r)])
def pyramid(a,h,r,hah):
    # angulo HAH -> altura sobre el plano de H (esfera de radio r)
    s=2/3**.5*sin(radians(hah)/2)*r; z=(r*r-s*s)**.5
    return xyz([(a,0,0,0)]+[(h,s*cos(radians(k)),s*sin(radians(k)),z) for k in (0,120,240)])
H2O=bent('O','H',0.9572,104.52)
NH2=bent('N','H',1.024,103.4)
def run(tag,geom,basis,method,ref,na,nb,work,adpt='',field=None,tol='1e-8',cycles=150,grid='75x302'):
    """Corre el batch y devuelve (energia, salida). adpt: lineas extra de ADPT (vacio = sin ADPT)."""
    w=Path(work)/tag; w.mkdir(parents=True)
    (w/'g.xyz').write_text(geom); shutil.copy(LIB,w/'BASIS')
    aux='' if method=='Hartree-Fock' else 'AUX_BASIS GENERATED\n'
    (w/'job.inp').write_text(f'GEOMETRY XYZ g.xyz\nQUANTUM_HYDROGENS NONE\nBASIS ELECTRON {basis}\n{aux}GRID {grid}\nGAS ELECTRON ALPHA {na}\nGAS ELECTRON BETA {nb}\nSCF {method}\nREFERENCE {ref}\nTOLERANCE {tol}\nMAX_CYCLES {cycles}\n{adpt}OUTPUT res\nEND\n')
    env=dict(os.environ,OMP_NUM_THREADS='2',OPENBLAS_NUM_THREADS='1',AGAVE_BASIS=str(w/'BASIS'),AGAVE_LANG='en')
    if field: env['AGAVE_STATIC_FIELD']=field
    r=subprocess.run([str(EXE),'job.inp'],cwd=w,env=env,text=True,capture_output=True,timeout=1500)
    out=r.stdout+r.stderr
    e=[float(m.group(1)) for m in re.finditer(r'^Energy: \d+ (\S+)',out,re.M)]
    assert e and 'SCF FAILED' not in out and 'certify=passed' in out.split('Energy:')[-1],(tag,out[-1500:])
    return e[-1],out
def par(jobs,workers=4):
    """jobs: {nombre: (args, kwargs)} para run; devuelve {nombre: (E,out)}."""
    with ThreadPoolExecutor(workers) as ex:
        fs={k:ex.submit(run,k,*a,**kw) for k,(a,kw) in jobs.items()}
        return {k:f.result() for k,f in fs.items()}
def orb(out,kind):
    return float(re.search(r'ADPT %s orbital \d+: binding = (\S+) eV'%kind,out).group(1))
def alpha(out):
    m=re.search(r'ADPT polarizability.*xx=(\S+) yy=(\S+) zz=(\S+).*mean=(\S+)',out)
    return tuple(map(float,m.groups()))
def tmp(prefix): return tempfile.mkdtemp(prefix=prefix)
def orbk(out,kind):
    """(binding, Koopmans) en eV del orbital HOMO o LUMO de la salida ADPT."""
    m=re.search(r'ADPT %s orbital \d+: binding = (\S+) eV  \(Koopmans (\S+) eV\)'%kind,out)
    return float(m.group(1)),float(m.group(2))
def hermite(lo,hi):
    """E(n=1)-E(n=0) del orbital en eV con extremos: lo=(binding,Koop) del orbital vacio (LUMO del N-1), hi del lleno (HOMO del N).
    eps=-Koop; F1=2(Koop-binding) en el LUMO y 2(binding-Koop) en el HOMO; Euler-Maclaurin con error de 4.o orden."""
    (bl,kl),(bh,kh)=lo,hi
    e0,e1=-kl,-kh; f0=2*(kl-bl); f1=2*(bh-kh)
    return 0.5*(e0+e1)-(f1-f0)/12
ADFF='ADPT ON\nADPT_SPECIES ELECTRON\nADPT_POLARIZABILITY OFF\n'
ADPOL='ADPT ON\nADPT_SPECIES ELECTRON\nADPT_POLARIZABILITY ON\n'
def refs(sistema,metodo):
    """valor de tests/referencias/roks_adpt_tesis.csv (alpha media) por sistema y metodo exacto."""
    import csv
    for r in csv.DictReader(l for l in open(ROOT/'tests/referencias/roks_adpt_tesis.csv') if not l.startswith('#')):
        if r['sistema']==sistema and r['metodo']==metodo: return float(r['valor'])
def ff_mean(base,geom,basis,ref,na,nb,work,axes,F=0.002):
    """alfa media por campo finito (derivada central del dipolo) sumando los ejes dados y un peso por eje."""
    jobs={}
    for ax,wt in axes:
        for s in (1,-1):
            v=['0','0','0']; v['xyz'.index(ax)]='%g'%(s*F)
            jobs[f'{base}_{ax}{"p" if s>0 else "m"}']=((geom,basis,'Dirac-VWN',ref,na,nb,work),dict(field=' '.join(v),adpt=ADFF))
    return jobs
def ff_alpha(res,base,axes,F=0.002):
    tot=0
    for ax,wt in axes:
        i='xyz'.index(ax)
        d=lambda k: [float(x) for x in re.findall(r'SPECIES DIPOLE 0 \(a\.u\.\): (\S+) (\S+) (\S+)',res[k][1])[-1]][i]
        tot+=wt*(d(f'{base}_{ax}p')-d(f'{base}_{ax}m'))/(2*F)
    return abs(tot)
