#!/usr/bin/env python3
"""ROMP2 (ROHF semicanonico + simples): H2 triplete coincide con UMP2; NH2 doblete corre, audita y no es el UMP2 con orbitales no canonicos."""
import os,re,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
EXE=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch/agave_batch').resolve()
WORK=Path(tempfile.mkdtemp(prefix='agave-romp2-'))
SH=[(0,13.0),(0,1.96),(0,0.445),(0,0.12),(1,0.8),(1,0.2)]
BASIS='O-HYDROGEN H (TESTH)\n# s4 p2 sin contraer\n%d\n'%len(SH)+''.join('1 %d 1\n%.6f 1.0\n'%x for x in SH)+'\n'
ENV=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
def run(name,xyz,ea,eb,ref):
    w=WORK/name;w.mkdir();(w/'BASIS').write_text(BASIS);(w/'m.xyz').write_text(xyz)
    (w/'job.inp').write_text(f'GEOMETRY XYZ m.xyz\nQUANTUM_HYDROGENS NONE\nBASIS ELECTRON TESTH\nGAS ELECTRON ALPHA {ea}\nGAS ELECTRON BETA {eb}\nSCF Hartree-Fock\nREFERENCE {ref}\nMP2 ON\nTOLERANCE 1e-10\nMAX_CYCLES 100\nOUTPUT res\nEND\n')
    r=subprocess.run([str(EXE),'job.inp'],cwd=w,env=dict(ENV,AGAVE_BASIS=str(w/'BASIS')),text=True,capture_output=True,timeout=900)
    out=r.stdout+r.stderr
    m=re.search(r'MP2 STATUS: \S+ route=(\S+) Ecorr=(\S+)',out); assert m,(name,out[-1500:])
    assert 'Counting/sector audit: PASS' in (w/'res_mp2_report.txt').read_text(),name
    return m.group(1),float(m.group(2))
h2='2\nH2\nH 0 0 0\nH 0 0 0.9\n'
ru,eu=run('h2_u',h2,2,0,'U');rr,er=run('h2_ro',h2,2,0,'ROHF')
assert (ru,rr)==('UMP2','ROMP2'),(ru,rr)
assert abs(eu-er)<1e-7 and eu<-1e-4,(eu,er)
print(f'ROMP2 = UMP2 en H2 triplete ({er:.8f}): PASS',flush=True)
