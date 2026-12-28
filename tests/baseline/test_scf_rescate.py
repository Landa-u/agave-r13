#!/usr/bin/env python3
"""NO sin solucion aufbau entera: LEVEL_SHIFT, SMEAR y rescate automatico; lo que ya converge queda igual."""
import os,re,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
EXE=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch/agave_batch').resolve()
WORK=Path(tempfile.mkdtemp(prefix='agave-scf-rescate-'))
def run(name,extra,atoms='N 0 0 0\nO 0 0 1.15\n',a=8,b=7):
    w=WORK/name;w.mkdir();shutil.copy(ROOT/'tests/baseline/data/BASIS_ADPT',w/'BASIS')
    (w/'m.xyz').write_text(f'{atoms.count(chr(10))}\nx\n{atoms}')
    (w/'job.inp').write_text(f'GEOMETRY XYZ m.xyz\nBASIS ELECTRON DZVP\nAUX_BASIS GENERATED\nGRID 75x302\nQUANTUM_HYDROGENS NONE\nGAS ELECTRON ALPHA {a}\nGAS ELECTRON BETA {b}\nSCF Dirac-VWN\nREFERENCE U\nTOLERANCE 1e-8\n{extra}OUTPUT res\nEND\n')
    r=subprocess.run([str(EXE),'job.inp'],cwd=w,env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',AGAVE_BASIS=str(w/'BASIS')),text=True,capture_output=True,timeout=1800)
    return r.stdout+r.stderr
def energy(out): m=re.findall(r'^Energy: \d+ (\S+) .*?certify=(\S+)',out,re.M)[-1];assert m[1]=='passed',out[-2000:];return float(m[0])
def summary(name): return (WORK/name/'res_summary.txt').read_text()
# (a) rescate: el shift da un estado no aufbau y se rechaza, smear certifica
out=run('rescate','MAX_CYCLES 100\n')
assert 'user options not certified' in out and 'LEVEL_SHIFT 0.2 gave a non-aufbau state, rejected' in out,out[-3000:]
assert 'SCF WARNING: non-aufbau' not in summary('rescate')
e=energy(out);assert abs(e+128.944528)<2e-5,e
assert 'certified with SMEAR 0.001' in out and 'occupation 0.500' in out,out[-3000:]
print(f'NO rescatado con SMEAR, E={e:.9f}: PASS',flush=True)
# (b) clave LEVEL_SHIFT sola: converge y avisa que no es aufbau
out=run('shift','LEVEL_SHIFT 0.2\nMAX_CYCLES 40\n')
e=energy(out);assert abs(e+128.943955)<2e-5 and 'non-aufbau' in out and 'SCF RETRY' not in out,(e,out[-2000:])
assert 'non-aufbau' in summary('shift') and 'non-aufbau' in (WORK/'shift/res.out').read_text()
print(f'NO con LEVEL_SHIFT, E={e:.9f}: PASS',flush=True)
# (c) sin rescate falla como antes
for k,extra in enumerate(('SCF_RESCUE OFF\nMAX_CYCLES 100\n','SCF_RESCUE FALSE\nMAX_CYCLES 100\n','SCF_RESCUE 0\nMAX_CYCLES 100\n','MAX_CYCLES 99\n')):
    out=run(f'sin{k}',extra)
    assert 'SCF FAILED: Maximum number of SCF cycles reached' in out and 'SCF RETRY' not in out,(extra,out[-2000:])
print('SCF_RESCUE OFF/FALSE/0 o MAX_CYCLES<100: falla sin rescate: PASS',flush=True)
# (d) el gradiente no acepta ocupaciones fraccionarias
out=run('grad','SMEAR 0.001\nMAX_CYCLES 100\nGRADIENT ANALYTICAL\n')
energy(out);assert 'GRADIENT ERROR: not available with smeared' in out and 'GRADIENT: failed complete=no' in out,out[-2000:]
assert not list((WORK/'grad').glob('*gradient*'))
for f in ('res.certification.csv','res.agvchk'):
    t=(WORK/'grad'/f).read_text(errors='replace');assert 'gradient_vector' not in t and 'gradient_status' not in t and ',GRADIENT,' not in t,f
print('gradiente con SMEAR rechazado: PASS',flush=True)
# OPT con gradiente rechazado no publica fuerzas
out=run('opt','SMEAR 0.001\nMAX_CYCLES 100\nOPT ON\n')
assert 'reason=smeared_occupations_not_supported' in out and 'maxF=-1' in out,out[-2000:]
t=''.join(p.read_text(errors='replace') for p in (WORK/'opt').glob('res*') if p.is_file())
assert re.search(r'(?m)^1,scf_certified,',t) and not re.search(r'(?m)^1,(max_force|rms_force|opt_convergence),',t)
print('OPT con SMEAR: sin filas de fuerza: PASS',flush=True)
# el checkpoint guarda las claves de rescate y el reinicio las conserva
assert '\nSCF_OPTIONS 0.2' in (WORK/'shift/res.agvchk').read_text(errors='replace')
again=WORK/'shift/res.agvchk'
run('restart',f'RESTART_CHECKPOINT {again}\nMAX_CYCLES 40\n')
assert '\nSCF_OPTIONS 0.2' in (WORK/'restart/res.agvchk').read_text(errors='replace')
print('checkpoint conserva LEVEL_SHIFT: PASS',flush=True)
# mermin con numero medio no entero (npart+frac)
out=run('medio','MERMIN ON\nTEMPERATURE 3000\nMAX_CYCLES 100\n',a=7.5,b=7)
energy(out);assert 'SCF FAILED' not in out,out[-2000:]
assert 'CONVERGED AND CERTIFIED' in summary('medio')
print('Mermin con 7.5 electrones alfa certifica: PASS',flush=True)
# mermin free con n fraccionario certifica
out=run('libre','MERMIN ON\nTEMPERATURE 3000\nSPIN_CONSTRAINT FREE\nMAX_CYCLES 100\n','O 0 0 0\nO 0 0 1.21\n',8.5,7)
energy(out);assert 'CONVERGED AND CERTIFIED' in summary('libre'),out[-2000:]
t=(WORK/'libre/res.agvchk').read_text(errors='replace')
i=t.index('PSP_minus_P,commutator_error,finite,pass');rows=re.findall(r'(?m)^\d+,\d+,ELECTRON,(?:[^,\n]*,){9}([^,\n]+),[^,\n]+,[01],[01]$',t[i:])
assert rows and '0.000000' not in rows,rows[:4]
print('Mermin FREE con 8.5/7 certifica: PASS',flush=True)
# un checkpoint sin SCF_OPTIONS restablece las claves
plain=WORK/'h2o_base/res.agvchk'
run('h2o_base','','O 0 0 0\nH 0.757 0.586 0\nH -0.757 0.586 0\n',5,5)
run('reset',f'LEVEL_SHIFT 0.3\nRESTART_CHECKPOINT {plain}\n','O 0 0 0\nH 0.757 0.586 0\nH -0.757 0.586 0\n',5,5)
assert 'SCF_OPTIONS' not in (WORK/'reset/res.agvchk').read_text(errors='replace')
print('checkpoint sin SCF_OPTIONS restablece: PASS',flush=True)
# nada certifica (tolerancia imposible): el estado final es el del usuario
h2='H 0 0 0\nH 0 0 0.765\n'
out=run('nada','RESIDUAL_TOLERANCE 1e-30\nMAX_CYCLES 100\n',h2,1,1)
assert 'restarting with user options' in out and 'final state is that of the user options' in out,out[-2000:]
s=summary('nada');assert 'Status: FAILED' in s and 'SCF retry configuration' not in s,s[:1500]
print('nada certifica: se repite el intento del usuario: PASS',flush=True)
# (e) lo que ya converge es identico con y sin rescate
water='O 0 0 0\nH 0.757 0.586 0\nH -0.757 0.586 0\n'
x=run('h2o','',water,5,5);y=run('h2o_off','SCF_RESCUE OFF\n',water,5,5)
assert energy(x)==energy(y) and 'SCF RETRY' not in x and 'SMEARING' not in x
print('H2O sin cambios: PASS')
shutil.rmtree(WORK)
