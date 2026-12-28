#!/usr/bin/env python3
"""Guardas de ADPT y del ajuste (DZVP, Dirac-VWN): LUMO de un espin vacio falla en vez de dar -119450 eV;
ADPT_KERNEL_RHO_MIN consta en resumen y CSV; un ajuste no fiable se nombra como causa del fallo del SCF."""
import csv,sys;sys.path.insert(0,__import__('os').path.dirname(__file__))
import subprocess,os
import adpt_util as u
from pathlib import Path
W=Path(u.tmp('agave-guardas-'))
def run(tag,geo,na,nb,extra):
    w=W/tag;w.mkdir();(w/'BASIS').write_bytes(u.LIB.read_bytes());(w/'mol.xyz').write_text(geo)
    (w/'job.inp').write_text(f'GEOMETRY XYZ mol.xyz\n{'' if 'QUANTUM_HYDROGENS' in extra else 'QUANTUM_HYDROGENS NONE'+chr(10)}BASIS ELECTRON DZVP\nAUX_BASIS GENERATED\nGRID 75x302\nGAS ELECTRON ALPHA {na}\nGAS ELECTRON BETA {nb}\nSCF Dirac-VWN\n{extra}OUTPUT res\nEND\n')
    p=subprocess.run([str(u.EXE),'job.inp'],cwd=w,env=dict(os.environ,OMP_NUM_THREADS='2',AGAVE_LANG='en',AGAVE_BASIS=str(w/'BASIS')),text=True,capture_output=True,timeout=900)
    return w,p.stdout+p.stderr
H=u.xyz([('H',0,0,0)])
w,o=run('H_beta',H,1,0,'ADPT ON\nADPT_SPIN BETA\nADPT_ORBITALS LUMO\nADPT_POLARIZABILITY ON\n')
assert 'has no electrons' in o and 'ADPT POSTPROCESS: FAILED' in o or 'ADPT LUMO orbital 1: FAILED' in o,o[-1500:]
assert len((w/'res_adpt.csv').read_text().splitlines())==1 and 'binding =' not in o,o[-1500:]
assert 'WARNING: ADPT_POLARIZABILITY without ADPT_KERNEL_RHO_MIN' in o
print('LUMO del espin vacio: falla y no escribe numero: PASS',flush=True)
w,o=run('H_clave',H,1,0,'ADPT ON\nADPT_ORBITALS HOMO\nADPT_POLARIZABILITY ON\nADPT_KERNEL_RHO_MIN 1e-5\n')
for f in ('res_adpt.csv','res_adpt_alpha.csv','res_adpt_fukui.csv'):
    assert all(float(x['kernel_rho_min'])==1e-5 for x in csv.DictReader((w/f).open())),f
assert 'ADPT kernel rho_min: 1e-05' in (w/'res_summary.txt').read_text() and 'WARNING: ADPT_POL' not in o,(w/'res_summary.txt').read_text()
print('ADPT_KERNEL_RHO_MIN en resumen y CSV: PASS',flush=True)
w,o=run('ajuste',u.xyz([('H',0,0,0),('H',0,0,0.02)]),1,1,'AUX_METRIC_THRESHOLD 1e-16\n')
t=(w/'res_summary.txt').read_text()+(w/'res.certification.csv').read_text()
assert 'SCF FAILED: Density fitting solve is not reliable' in o and 'Failure reason: Density fitting solve' in t and 'Maximum number' not in o,(o[-800:],t[:1500])
print('ajuste no fiable: causa del fallo en salida y resumen: PASS',flush=True)
w,o=run('residuo',u.xyz([('H',0,0,0),('H',0,0,0.765)]),1,1,'MAX_CYCLES 20\nDIIS OFF\nFREQUENCY ON\nFREQ_MAX_FORCE 1\nRAMAN ON\n')
assert 'HESSIAN: FAILED' in o and 'need RESIDUAL_TOLERANCE 1e-09' in o and 'RAMAN ACTIVITIES' not in o and not (w/'res_frequencies.csv').exists(),o[-1500:]
print('residuo de las derivadas no alcanzado: falla y no da intensidades: PASS',flush=True)
# estabilidad de la respuesta: H2 restringido pasa la inestabilidad de triplete cerca de 1.75 A; un H cuantico no es motivo de aviso
AD='REFERENCE R\nADPT ON\nADPT_ORBITALS HOMO\nADPT_POLARIZABILITY ON\nADPT_KERNEL_RHO_MIN 0\n'
for d,cerca,neg in ((0.74,0,0),(1.75,1,1),(3.0,0,1)):
    w,o=run(f'H2_{d}',u.diatomic('H','H',d),1,1,AD)
    assert ('is close to zero' in o)==bool(cerca) and ('has a negative eigenvalue' in o)==bool(neg),(d,[l for l in o.splitlines() if 'eigenvalue' in l])
os.environ['AGAVE_NUCLEAR_BASIS']=str(u.ROOT/'data/NUCLEAR_BASIS/PB45_AGAVE')
w,o=run('H2_q',u.diatomic('H','H',0.74),1,1,'REFERENCE U\nADPT ON\nADPT_ORBITALS HOMO\nADPT_POLARIZABILITY ON\nBASIS HYDROGEN PB4-D\nQUANTUM_HYDROGENS 1\n')
a=u.alpha(o);assert 'eigenvalue (' not in o and 'close to zero' not in o.replace('closest to zero','') and abs(a[2]-7.162)<0.01,(a,o[-800:])
print('inestabilidad del SCF avisada (1.75 y 3.0 A), sin aviso falso en 0.74 A ni con H cuantico: PASS',flush=True)
