#!/usr/bin/env python3
"""OPT con Mermin (ADFT, T fija): objetivo = A = E-TS, la misma cantidad que deriva el gradiente; A no sube y converge. Vale para ADFT (3000 K) y HF (25000 K: el gap HF exige T alta para ocupaciones fraccionarias); ROKS con Mermin se rechaza."""
import csv,os,re,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
EXE=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch/agave_batch').resolve()
WORK=Path(tempfile.mkdtemp(prefix='agave-mermin-opt-'))
def run(name,xyz,basis,ea,eb,method,ref,data,extra='',T=3000):
    w=WORK/name;w.mkdir();shutil.copy(data/'BASIS',w/'BASIS');(w/'m.xyz').write_text(xyz)
    aux='' if method=='Hartree-Fock' else 'AUX_BASIS GENERATED\nGRID 75x302\n'
    (w/'job.inp').write_text(f'GEOMETRY XYZ m.xyz\nBASIS ELECTRON {basis}\n{aux}QUANTUM_HYDROGENS NONE\nGAS ELECTRON ALPHA {ea}\nGAS ELECTRON BETA {eb}\nSCF {method}\nREFERENCE {ref}\nTOLERANCE 1e-8\nMAX_CYCLES 100\nMERMIN ON\nTEMPERATURE {T}\nOPT ON\nOPT_MAX_CYCLES 30\n{extra}OUTPUT res\nEND\n')
    r=subprocess.run([str(EXE),'job.inp'],cwd=w,env=dict(os.environ,OMP_NUM_THREADS='8',AGAVE_BASIS=str(w/'BASIS')),text=True,capture_output=True,timeout=1800)
    return w,r.stdout+r.stderr
def col(w,name):
    rows=csv.reader((w/'res.certification.csv').read_text().splitlines()[2:])
    return [r[6] for r in rows if len(r)>10 and r[5]==name]
water='3\nw\nO 0 0 0\nH 0 0.9 0.586\nH 0 -0.9 0.586\n'
D=ROOT/'tests/mp2/multicomponent/data'
def opt_a(name,method,T,ref='R',ea=5,eb=5):
    w,out=run(name,water,'MINIMAL-MC-MP2',ea,eb,method,ref,D,T=T)
    assert 'OPT STATUS: CONVERGED' in out,out[-800:]
    old=col(w,'opt_steps.old_energy');new=col(w,'opt_steps.new_energy');acc=col(w,'opt_steps.accepted')
    ids=range(len(old));assert len(ids)>=3
    prev=None
    for k in ids:
        o,n=float(old[k]),float(new[k])
        if acc[k]=='1': assert n<=o+1e-10,(k,o,n)               # A no sube en pasos aceptados
        if prev is not None: assert abs(o-prev)<1e-9,(k,o,prev)  # el objetivo es continuo entre pasos
        prev=n
    s=(w/'res_summary.txt').read_text()
    A=float(re.search(r'Helmholtz free energy A \(Eh\): (\S+)',s).group(1));E=float(re.search(r'Final energy: (\S+)',s).group(1))
    assert abs(prev-A)<1e-9 and abs(prev-E)>1e-4,(prev,A,E)
    print(f'OPT {method} {ref} H2O {T} K: {len(ids)} ciclos, A final={A:.10f} (E={E:.10f}), A no sube: PASS',flush=True)
# (a) estirado: converge y la energia optimizada es A, no E
opt_a('opt','Dirac-VWN',3000)
opt_a('opt_hf','Hartree-Fock',25000)
opt_a('opt_hf_u','Hartree-Fock',25000,'U',5,4)
# (b) ROKS con Mermin: gradiente no validado, OPT lo rechaza con mensaje
w,out=run('roks',water,'MINIMAL-MC-MP2',5,4,'Dirac-VWN','ROKS',D)
assert 'Mermin free-energy gradient is validated only' in out and 'OPT STATUS: CONVERGED' not in out,out[-600:]
assert not col(w,'opt_steps.accepted') or all(v=='0' for v in col(w,'opt_steps.accepted'))
print('OPT Mermin roks: rechazado con mensaje: PASS',flush=True)
