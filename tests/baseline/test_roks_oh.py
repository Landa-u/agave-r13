#!/usr/bin/env python3
"""ROKS de OH (pi^3): cerrado y abierto casi degenerados, converge con el rescate de nivel. NH2 y NH sin el."""
import os,re,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
EXE=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch/agave_batch').resolve()
def run(ref,geo='O 0 0 0\nH 0 0 0.97',na=5,nb=4,method='Dirac-VWN'):
    w=Path(tempfile.mkdtemp(prefix='agave-oh-'));shutil.copy(os.environ.get('AGAVE_BASIS') or ROOT.parents[1]/'Nagual/BASIS',w/'BASIS')
    (w/'m.xyz').write_text(f'{len(geo.splitlines())}\nx\n{geo}\n')
    (w/'job.inp').write_text(f'GEOMETRY XYZ m.xyz\nBASIS ELECTRON DZVP\nQUANTUM_HYDROGENS NONE\nGAS ELECTRON ALPHA {na}\nGAS ELECTRON BETA {nb}\nSCF {method}\nREFERENCE {ref}\nOUTPUT res\nEND\n')
    out=subprocess.run([str(EXE),'job.inp'],cwd=w,env=dict(os.environ,OMP_NUM_THREADS='2',AGAVE_BASIS=str(w/'BASIS')),text=True,capture_output=True,timeout=800).stdout
    steps=re.findall(r'^Energy: (\d+) (\S+)',out,re.M)
    assert 'SCF FAILED' not in out and steps,(ref,out[-800:])
    return int(steps[-1][0]),float(steps[-1][1])
(n,ro),(_,uks)=run('ROKS'),run('U')
assert n<120 and 0<ro-uks<2e-3,(n,ro,uks)
print(f'OH ROKS: {n} ciclos, E={ro:.7f}, {ro-uks:.1e} Eh sobre UKS: PASS')
# el desplazamiento no debe fijar estados excitados (nh2, nh en hf)
for name,geo,na,nb,ref in (('NH2','N 0 0 0\nH 0 0.8 0.6\nH 0 -0.8 0.6',5,4,-55.566374),('NH','N 0 0 0\nH 0 0 1.04',5,3,-54.959154)):
    _,e=run('ROKS',geo,na,nb,'Hartree-Fock')
    assert abs(e-ref)<1e-5,(name,e,ref)
    print(f'{name} ROHF: estado fundamental {e:.6f}: PASS')
