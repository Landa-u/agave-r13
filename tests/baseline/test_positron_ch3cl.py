#!/usr/bin/env python3
"""CH3Cl + e+ (DZVP, ET-DIFFUSE, positron casi vacio): HF y ADFT no ligan; BN y BN-GGA sobreligan >10x el experimental.
Experimental 26 +- 6 meV (Swann y Gribakin 2021, medidas de Danielson y Surko). Documenta un limite: sin funcional e+e- util.
Tarda ~30 min (4 corridas en paralelo): no va en mapa_pruebas.csv, se corre a mano."""
import math,os,re,subprocess,sys,tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
EXE=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch/agave_batch').resolve()
W=Path(tempfile.mkdtemp(prefix='agave-ch3cl-'));MEV=27211.386;EXPT=26.0
KS='AUX_BASIS GENERATED\nGRID 75x302\nSCF Dirac-VWN\nTOLERANCE 1e-9\nRESIDUAL_TOLERANCE 1e-7\n'
def geom():
    t=math.radians(180-108.2);r=1.085;s=r*math.sin(t);z=r*math.cos(t)
    return f'5\nCH3Cl\nC 0 0 0\nCl 0 0 -1.781\nH {s:.5f} 0 {z:.5f}\nH {-s/2:.5f} {s*3**.5/2:.5f} {z:.5f}\nH {-s/2:.5f} {-s*3**.5/2:.5f} {z:.5f}\n'
def run(tag,body):
    w=W/tag;w.mkdir();(w/'m.xyz').write_text(geom())
    (w/'job.inp').write_text('GEOMETRY XYZ m.xyz\nQUANTUM_HYDROGENS NONE\nBASIS ELECTRON DZVP\nBASIS POSITRON ET-DIFFUSE\nGAS ELECTRON ALPHA 13\nGAS ELECTRON BETA 13\n'
        'GAS POSITRON ALPHA 0.000001\nGAS POSITRON BETA 0\nREFERENCE U\nMAX_CYCLES 200\n'+body+'OUTPUT res\nEND\n')
    r=subprocess.run([str(EXE),'job.inp'],cwd=w,env=dict(os.environ,OMP_NUM_THREADS='1',AGAVE_BASIS=str(ROOT/'data/BASIS')),text=True,capture_output=True,timeout=3600)
    assert 'Certified final matrices: YES' in (w/'res_summary.txt').read_text(),(tag,(r.stdout+r.stderr)[-800:])
    t=(w/'res.agvchk').read_text(errors='replace').split();k=[i for i,x in enumerate(t) if x=='SPECIES' and t[i+1]=='1'][0]
    return -float(t[t.index('MOE',k)+1])*MEV      # ligadura = -eps del positron, meV
J={'HF':'SCF Hartree-Fock\nTOLERANCE 1e-9\n','ADFT':KS,'BN':KS+'EPC BN\n','BN-GGA':KS+'EPC BN-GGA\n'}
with ThreadPoolExecutor(4) as ex: B=dict(zip(J,ex.map(lambda k:run(k,J[k]),J)))
for k,v in B.items(): print(f'CH3Cl+e+ {k}: ligadura {v:.2f} meV (experimental {EXPT:.0f} +- 6)',flush=True)
assert B['HF']<1.0 and B['ADFT']<1.0,B                    # sin polarizacion no hay estado ligado
assert B['BN']>10*EXPT and B['BN-GGA']>10*EXPT,B          # medido (dzvp): 5113 y 1448 meV; hf y adft ~0.1 meV
print('test_positron_ch3cl: PASS')
