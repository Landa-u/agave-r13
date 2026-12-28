#!/usr/bin/env python3
"""ADPT: I (HOMO) y A (LUMO) de H2O contra DeltaSCF del mismo programa (UKS, Dirac-VWN)."""
import os,re,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
EXE=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch/agave_batch').resolve()
WORK=Path(tempfile.mkdtemp(prefix='agave-adpt-ia-'))
DATA=ROOT/'tests/mp2/multicomponent/data'
ENV=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
def run(name,ea,eb,adpt=False,ref='U'):
    w=WORK/name;w.mkdir();shutil.copy(DATA/'BASIS',w/'BASIS');shutil.copy(DATA/'water.xyz',w/'water.xyz')
    ad='ADPT ON\nADPT_SPECIES ELECTRON\nADPT_SPIN ALPHA\nADPT_ORBITALS HOMO,LUMO\n' if adpt else ''
    (w/'job.inp').write_text(f'GEOMETRY XYZ water.xyz\nBASIS ELECTRON MINIMAL-MC-MP2\nAUX_BASIS GENERATED\nGRID 75x302\nQUANTUM_HYDROGENS NONE\nGAS ELECTRON ALPHA {ea}\nGAS ELECTRON BETA {eb}\nSCF Dirac-VWN\nREFERENCE {ref}\nTOLERANCE 1e-7\nMAX_CYCLES 150\n{ad}OUTPUT res\nEND\n')
    r=subprocess.run([str(EXE),'job.inp'],cwd=w,env=dict(ENV,AGAVE_BASIS=str(w/'BASIS')),text=True,capture_output=True,timeout=600)
    out=r.stdout+r.stderr;assert 'SCF FAILED' not in out,(name,out[-1200:])
    return [float(m.group(1)) for m in re.finditer(r'^Energy: \d+ (\S+)',out,re.M)][-1],out
e0,out=run('n0',5,5,True);ec,_=run('cat',4,5);ea,_=run('an',6,5)
I=(ec-e0)*27.211386;A=(e0-ea)*27.211386
ai=float(re.search(r'HOMO orbital \d+: binding = (\S+) eV',out).group(1));aa=float(re.search(r'LUMO orbital \d+: binding = (\S+) eV',out).group(1))
print(f'I: ADPT {ai:.3f} dSCF {I:.3f}; A: ADPT {aa:.3f} dSCF {A:.3f}')
assert abs(ai-I)<0.1*abs(I),(ai,I)
assert abs(aa-A)<0.25*abs(A)+1.0,(aa,A)
print('ADPT I y A vs DeltaSCF: PASS',flush=True)

# ROKS = UKS en un doblete (H2O+): I y A de ADPT con REFERENCE ROKS
_,ou=run('d_u',5,4,True,'U');_,orr=run('d_ro',5,4,True,'ROKS')
def ia(o): return [float(re.search(r'%s orbital \d+: binding = (\S+) eV'%k,o).group(1)) for k in ('HOMO','LUMO')]
(iu,au),(ir,ar)=ia(ou),ia(orr)
print(f'H2O+ doblete: UKS I {iu:.3f} A {au:.3f}; ROKS I {ir:.3f} A {ar:.3f}')
assert abs(ir-iu)<0.03*abs(iu),(iu,ir)
assert abs(ar-au)<0.05*abs(au)+0.3,(au,ar)
print('ADPT ROKS orbitales (I, A) vs UKS: PASS',flush=True)
