#!/usr/bin/env python3
"""ADPT polarizabilidad vs campo finito del mismo programa (H2O cerrado y H2O+ doblete UKS, Dirac-VWN)."""
import os,re,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
EXE=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch/agave_batch').resolve()
WORK=Path(tempfile.mkdtemp(prefix='agave-polar-ff-'))
DATA=ROOT/'tests/mp2/multicomponent/data'
ENV=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
def run(name,ea,eb,field=None):
    w=WORK/name;w.mkdir();shutil.copy(DATA/'BASIS',w/'BASIS');shutil.copy(DATA/'water.xyz',w/'water.xyz')
    (w/'job.inp').write_text(f'GEOMETRY XYZ water.xyz\nBASIS ELECTRON MINIMAL-MC-MP2\nAUX_BASIS GENERATED\nGRID 75x302\nQUANTUM_HYDROGENS NONE\nGAS ELECTRON ALPHA {ea}\nGAS ELECTRON BETA {eb}\nSCF Dirac-VWN\nREFERENCE U\nTOLERANCE 1e-7\nMAX_CYCLES 150\nADPT ON\nADPT_SPECIES ELECTRON\nADPT_POLARIZABILITY {"OFF" if field else "ON"}\nOUTPUT res\nEND\n')
    env=dict(ENV,AGAVE_BASIS=str(w/'BASIS'))
    if field: env['AGAVE_STATIC_FIELD']=field
    out=subprocess.run([str(EXE),'job.inp'],cwd=w,env=env,text=True,capture_output=True,timeout=600)
    t=out.stdout+out.stderr;assert 'SCF FAILED' not in t,(name,t[-1200:])
    return t
def ff(t): return [float(x) for x in re.findall(r'SPECIES DIPOLE 0 \(a\.u\.\): (\S+) (\S+) (\S+)',t)[-1]]
F=0.002
for tag,ea,eb in (('closed',5,5),('doublet',5,4)):
    ad=run(tag+'_adpt',ea,eb)
    m=re.search(r'ADPT polarizability.*xx=(\S+) yy=(\S+) zz=(\S+)',ad);axx,ayy,azz=map(float,m.groups())
    import csv  # res_adpt_alpha.csv: columnas i,j,alpha_au con los nueve elementos del tensor
    T={(x['i'],x['j']):float(x['alpha_au']) for x in csv.DictReader((WORK/(tag+'_adpt')/'res_adpt_alpha.csv').open())}
    assert len(T)==9 and abs(T['x','x']-axx)<1e-4 and abs(T['z','z']-azz)<1e-4,T
    for axis,val,fld in (('z',azz,('0 0 %g','0 0 %g')),('x',axx,('%g 0 0','%g 0 0'))):
        p=ff(run(f'{tag}_{axis}p',ea,eb,fld[0]%F));n=ff(run(f'{tag}_{axis}m',ea,eb,fld[1]%-F))
        i=2 if axis=='z' else 0
        a_ff=(p[i]-n[i])/(2*F)
        print(f'{tag} alpha_{axis}{axis}: ADPT {val:.4f} FF {a_ff:.4f}',flush=True)
        assert abs(val-abs(a_ff))<0.01*abs(a_ff)+0.02,(tag,axis,val,a_ff)
print('ADPT polarizabilidad vs campo finito: PASS',flush=True)
