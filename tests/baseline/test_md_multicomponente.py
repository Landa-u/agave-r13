#!/usr/bin/env python3
"""MD multicomponente (BO sobre los centros clasicos): la energia conservada se mantiene y su error escala como dt^2.
Casos: protón cuántico en ADFT (OH), hidrógenos cuánticos en HF (agua), y Nosé-Hoover con protón."""
import csv,os,subprocess,sys,tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
EXE=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch/agave_batch').resolve()
WORK=Path(tempfile.mkdtemp(prefix='agave-md-mc-'))
OH='2\nOH\nO 0 0 0\nH 0 0 0.97\n'
WATER='3\nw\nO 0 0 0\nH 0 0.757 0.586\nH 0 -0.70 0.62\n'
ADFT_P=('GAS ELECTRON ALPHA 5\nGAS ELECTRON BETA 5\nAUX_BASIS GENERATED\nGRID 75x302\nSCF Dirac-VWN\nREFERENCE U\n'
        'BASIS PROTON PROTON-DZVP\nQUANTUM_HYDROGENS NONE\nGAS PROTON ALPHA 1\nGAS PROTON BETA 0\n')
HF_H=('GAS ELECTRON ALPHA 5\nGAS ELECTRON BETA 5\nSCF Hartree-Fock\nDIIS ON\nBASIS HYDROGEN PB4-D\nQUANTUM_HYDROGENS ALL\n'
      'HYDROGEN_WAVEFUNCTION HARTREE_PRODUCT\n')
def run(name,xyz,body,steps,dt,thermostat='NONE'):
    w=WORK/name;w.mkdir()
    (w/'BASIS').write_text((ROOT/'tests/baseline/data/BASIS_ADPT').read_text())
    (w/'m.xyz').write_text(xyz)
    (w/'job.inp').write_text('GEOMETRY XYZ m.xyz\nBASIS ELECTRON DZVP\n'+body+'TOLERANCE 1e-9\nRESIDUAL_TOLERANCE 1e-8\nDENSITY_TOLERANCE 1e-8\nMAX_CYCLES 300\n'
        f'MD ON\nMD_STEPS {steps}\nMD_TIMESTEP {dt}\nMD_THERMOSTAT {thermostat}\nMD_TEMPERATURE 300\nOUTPUT res\nEND\n')
    env=dict(os.environ,OMP_NUM_THREADS='2',AGAVE_BASIS=str(w/'BASIS'),AGAVE_NUCLEAR_BASIS=str(ROOT/'data/NUCLEAR_BASIS/PB45_AGAVE'))
    out=subprocess.run([str(EXE),'job.inp'],cwd=w,env=env,text=True,capture_output=True,timeout=1500)
    text=out.stdout+out.stderr
    assert 'MD STATUS: COMPLETED' in text,(name,text[-1500:])
    e=[float(r['conserved_Eh']) for r in csv.DictReader((w/'res_md_steps.csv').read_text().splitlines())]
    return max(abs(x-e[0]) for x in e)
def pair(label,xyz,body,steps,dt,tol,thermostat='NONE'):
    with ThreadPoolExecutor(2) as ex:
        fa=ex.submit(run,label+'_a',xyz,body,steps,dt,thermostat);fb=ex.submit(run,label+'_b',xyz,body,steps//2,2*dt,thermostat)
        a,b=fa.result(),fb.result()
    print(f'{label}: deriva {a:.1e} Eh con dt={dt} fs, {b:.1e} con {2*dt} fs (razon {b/a:.2f})',flush=True)
    assert a<tol and b<4*tol,(label,a,b)
    assert 3.3<b/a<4.7,(label,a,b)                      # error de verlet: dt^2
pair('adft_proton',OH,ADFT_P,20,0.2,5e-5)
pair('adft_proton_nose_hoover',OH,ADFT_P,20,0.2,5e-5,'NOSE_HOOVER')
pair('hf_hidrogeno',WATER,HF_H,10,0.2,5e-5)
print('PASS',flush=True)
