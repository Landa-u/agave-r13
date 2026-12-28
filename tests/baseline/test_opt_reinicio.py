#!/usr/bin/env python3
"""OPT reiniciada desde el checkpoint (RESTART) conserva el Hessiano (<base>_opt_hessian.txt): 2 ciclos + reinicio dan
las mismas energias que la corrida entera con BFGS y RFO; sin el archivo, u otro metodo, avisa y arranca de cero."""
import os,re,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
EXE=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch/agave_batch').resolve()
BASIS=os.environ.get('AGAVE_BASIS') or str(ROOT.parents[1]/'Nagual/BASIS')
WORK=Path(tempfile.mkdtemp(prefix='agave-opt-reinicio-'))
def run(name,method,extra=''):
    w=WORK/name;w.mkdir();(w/'m.xyz').write_text('3\nw\nO 0 0 0\nH 0.05 0.95 0.75\nH 0 -0.72 0.70\n')
    (w/'job.inp').write_text(f'GEOMETRY XYZ m.xyz\nBASIS ELECTRON STO-3G\nQUANTUM_HYDROGENS NONE\nGAS ELECTRON ALPHA 5\nGAS ELECTRON BETA 5\nSCF Hartree-Fock\nREFERENCE R\nTOLERANCE 1e-9\nOPT ON\nOPT_METHOD {method}\n{extra}\nOUTPUT res\nEND\n')
    r=subprocess.run([str(EXE),'job.inp'],cwd=w,env=dict(os.environ,OMP_NUM_THREADS=os.environ.get('OMP_NUM_THREADS','2'),AGAVE_BASIS=BASIS),text=True,capture_output=True,timeout=800)
    o=r.stdout+r.stderr
    return w,o,[float(e) for e in re.findall(r'OPT: cycle=\d+ E=(\S+)',o)]
for method in ('BFGS','RFO'):
    _,o,whole=run(method,method); assert 'OPT STATUS: CONVERGED' in o,o[-1500:]
    w,_,first=run(method+'_1',method,'OPT_MAX_CYCLES 2'); assert len(first)==2
    back=f'RESTART {w}/res.agvchk'
    _,o,rest=run(method+'_2',method,back)
    assert 'OPT RESTART: Hessian kept' in o and 'OPT STATUS: CONVERGED' in o,o[-1500:]
    both=first+rest
    assert len(both)==len(whole) and max(abs(a-b) for a,b in zip(both,whole))<1e-8,(whole,both)
    print(f'{method}: 2+{len(rest)} ciclos iguales a {len(whole)}: PASS',flush=True)
_,o,_=run('otro','BFGS',back+'\nOPT_MAX_CYCLES 1'); assert 'new initial Hessian, it was made with OPT_METHOD RFO' in o,o[-800:]
b=WORK/'base';b.mkdir()   # mismo nombre y geometria, otra base: el Hessiano no vale
for f in ('res.agvchk','res_opt_hessian.txt'): (b/f).write_bytes((w/f).read_bytes())
t=(b/'res_opt_hessian.txt').read_text(); (b/'res_opt_hessian.txt').write_text(t.replace('STO-3G','DZVP',1))
_,o,_=run('otra_base','RFO',f'RESTART {b}/res.agvchk\nOPT_MAX_CYCLES 1'); assert 'new initial Hessian, it was made with Hartree-Fock' in o,o[-800:]
(w/'res_opt_hessian.txt').unlink()
_,o,_=run('sin','RFO',back+'\nOPT_MAX_CYCLES 1'); assert 'OPT RESTART: new initial Hessian, no readable file' in o,o[-800:]
print('otro metodo o archivo ausente: Hessiano nuevo con aviso: PASS')
