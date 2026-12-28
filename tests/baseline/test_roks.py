#!/usr/bin/env python3
"""ROKS/ROHF (REFERENCE ROKS): closed shell = RKS, open shell is variational above UKS and certifies."""
import os,re,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
EXE=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch/agave_batch').resolve()
WORK=Path(tempfile.mkdtemp(prefix='agave-roks-'))
DATA=ROOT/'tests/mp2/multicomponent/data'
ENV=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
def run(name,ea,eb,ref,method='Dirac-VWN',adpt=False,xyz='oxygen.xyz'):
    w=WORK/f'{method}_{name}';w.mkdir();shutil.copy(DATA/'BASIS',w/'BASIS');shutil.copy(DATA/'oxygen.xyz',w/'oxygen.xyz');shutil.copy(DATA/'water.xyz',w/'water.xyz')
    ad='ADPT ON\nADPT_SPECIES ELECTRON\nADPT_POLARIZABILITY ON\n' if adpt else ''
    aux='AUX_BASIS GENERATED\n' if method!='Hartree-Fock' else ''
    (w/'job.inp').write_text(f'GEOMETRY XYZ {xyz}\nBASIS ELECTRON MINIMAL-MC-MP2\n{aux}GRID 75x302\nQUANTUM_HYDROGENS NONE\nGAS ELECTRON ALPHA {ea}\nGAS ELECTRON BETA {eb}\nSCF {method}\nREFERENCE {ref}\nTOLERANCE 1e-7\nMAX_CYCLES 80\n{ad}OUTPUT res\nEND\n')
    r=subprocess.run([str(EXE),'job.inp'],cwd=w,env=dict(ENV,AGAVE_BASIS=str(w/'BASIS')),text=True,capture_output=True,timeout=600)
    out=r.stdout+r.stderr
    assert 'SCF FAILED' not in out,(name,out[-1500:])
    e=[float(m.group(1)) for m in re.finditer(r'^Energy: \d+ (\S+)',out,re.M)][-1]
    return e,out
for method in ('Dirac-VWN','Hartree-Fock'):
    er,_=run('closed_r',4,4,'R',method);ek,_=run('closed_ro',4,4,'ROKS',method)
    assert abs(er-ek)<1e-7,(method,er,ek)
    eu,_=run('open_u',5,3,'U',method);eo,out=run('open_ro',5,3,'ROKS',method)
    assert eo>eu-1e-9 and eo-eu<0.05,(method,eu,eo)
    assert 'certify=passed' in out,out[-800:]
    print(f'{method}: closed shell ROKS=R, triplet ROKS-UKS={eo-eu:.3e} Eh: PASS',flush=True)

def alpha(out): return float(re.search(r'ADPT polarizability.*mean=(\S+)',out).group(1))
_,o1=run('pol_r',5,5,'R',adpt=True,xyz='water.xyz');_,o2=run('pol_ro',5,5,'ROKS',adpt=True,xyz='water.xyz')
assert abs(alpha(o1)-alpha(o2))<1e-4,(alpha(o1),alpha(o2))
_,o3=run('pol_u',5,4,'U',adpt=True,xyz='water.xyz');_,o4=run('pol_ro_open',5,4,'ROKS',adpt=True,xyz='water.xyz')
assert abs(alpha(o3)-alpha(o4))<0.05*alpha(o3),(alpha(o3),alpha(o4))
print(f'ADPT polarizability: closed ROKS=R, cation ROKS/UKS={alpha(o4)/alpha(o3):.4f}: PASS',flush=True)
