#!/usr/bin/env python3
"""MD con MERMIN: las fuerzas son de A=E-TS y el potencial tambien, asi la energia total se conserva (error ~dt^2)."""
import csv,os,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
EXE=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch/agave_batch').resolve()
BASIS=os.environ.get('AGAVE_BASIS') or str(ROOT.parents[1]/'Nagual/BASIS')
def drift(steps,dt):
    w=Path(tempfile.mkdtemp(prefix='agave-md-mermin-'))
    (w/'m.xyz').write_text('2\nh2\nH 0 0 0\nH 0 0 0.9\n')
    (w/'job.inp').write_text(f'GEOMETRY XYZ m.xyz\nBASIS ELECTRON DZVP\nQUANTUM_HYDROGENS NONE\nGAS ELECTRON ALPHA 1\nGAS ELECTRON BETA 1\nSCF Hartree-Fock\nMERMIN ON\nTEMPERATURE 30000\nTOLERANCE 1e-11\nRESIDUAL_TOLERANCE 1e-9\nDENSITY_TOLERANCE 1e-9\nMAX_CYCLES 200\nMD ON\nMD_STEPS {steps}\nMD_TIMESTEP {dt}\nMD_SEED 7\nOUTPUT res\nEND\n')
    out=subprocess.run([str(EXE),'job.inp'],cwd=w,env=dict(os.environ,OMP_NUM_THREADS='1',AGAVE_BASIS=BASIS),text=True,capture_output=True,timeout=800).stdout
    assert 'MD STATUS: COMPLETED' in out,out[-1500:]
    e=[float(r['total_Eh']) for r in csv.DictReader((w/'res_md_steps.csv').read_text().splitlines())]
    return max(abs(x-e[0]) for x in e)
a,b=drift(200,0.05),drift(100,0.1)
assert a<5e-4 and 3.3<b/a<4.7,(a,b)
print(f'MD con Mermin: error de energia {a:.1e} Eh, {b/a:.2f} veces con el doble de paso: PASS')
