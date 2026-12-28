#!/usr/bin/env python3
"""Berendsen y Nose-Hoover contra deMon2k 6.3.5 paso a paso: H2 VWN/DZVP/GEN-A2*, 12 pasos de 0.25 fs (velocidades leidas).
deMon cuenta 6 grados y AGAVE 1 (sin P ni L): mismo bano con 6 veces la temperatura.
deMon escribe T antes del escalado de Berendsen: aqui ya se le aplico. deMon toma la mitad de la masa Q1, por eso la frecuencia
lleva raiz de 2 y solo coincide con un eslabon."""
import csv,math,os,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
EXE=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch/agave_batch').resolve()
BASIS=os.environ.get('AGAVE_BASIS') or str(ROOT.parents[1]/'Nagual/BASIS')
WORK=Path(tempfile.mkdtemp(prefix='agave-md-demon-'))
# paso: T (K), distancia (A); GRID FIXED FINE, SCF 1e-9
REF={'ber':{4:(982.699,0.820056),8:(898.987,0.717119),12:(83.005,0.652242)},
     'nhc':{4:(689.742,0.824350),8:(187.753,0.759384),12:(11.232,0.733847)}}
KEYS={'ber':'MD_THERMOSTAT BERENDSEN\nMD_TAU 5\nMD_TEMPERATURE 3600',
      'nhc':f'MD_THERMOSTAT NOSE_HOOVER\nMD_NHC_LENGTH 1\nMD_NHC_FREQUENCY {3000*math.sqrt(2):.8f}\nMD_TEMPERATURE 1800'}
for name in REF:
    w=WORK/name;w.mkdir();(w/'m.xyz').write_text('2\nh2\nH 0 0 0\nH 0 0 0.9\n')
    (w/'v.txt').write_text('0 0 1.245474887274e-03\n0 0 -1.245474887274e-03\n')
    (w/'job.inp').write_text(f'GEOMETRY XYZ m.xyz\nBASIS ELECTRON DZVP\nAUX_BASIS GENERATED\nGRID 75x302\nQUANTUM_HYDROGENS NONE\nGAS ELECTRON ALPHA 1\nGAS ELECTRON BETA 1\nSCF Dirac-VWN\nREFERENCE R\nTOLERANCE 1e-9\nMD ON\nMD_STEPS 12\nMD_TIMESTEP 0.25\nMD_VELOCITIES v.txt\n{KEYS[name]}\nOUTPUT res\nEND\n')
    r=subprocess.run([str(EXE),'job.inp'],cwd=w,env=dict(os.environ,OMP_NUM_THREADS=os.environ.get('OMP_NUM_THREADS','2'),AGAVE_BASIS=BASIS),text=True,capture_output=True,timeout=800)
    assert 'MD STATUS: COMPLETED' in r.stdout,(r.stdout+r.stderr)[-1500:]
    T=[float(x['temperature_K'])/6 for x in csv.DictReader((w/'res_md_steps.csv').read_text().splitlines())]
    l=(w/'res_md_trajectory.xyz').read_text().splitlines()
    R=[math.dist(*[list(map(float,q.split()[1:])) for q in l[i+2:i+4]]) for i in range(0,len(l),4)]
    dT=max(abs(T[k]-t) for k,(t,_) in REF[name].items()); dR=max(abs(R[k]-d) for k,(_,d) in REF[name].items())
    assert dT<1 and dR<1e-4,(name,dT,dR)
    print(f'{name}: 12 pasos, T dentro de {dT:.2f} K y distancia dentro de {dR:.1e} A de deMon2k: PASS',flush=True)
