#!/usr/bin/env python3
"""Mermin + ROKS: T->0 reproduce ROKS (1e-7); T finita da F=E-TS<=E, S>0; capa cerrada ROKS=R; magnetizacion libre se rechaza."""
import os,re,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
EXE=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch/agave_batch').resolve()
WORK=Path(tempfile.mkdtemp(prefix='agave-mermin-roks-'))
DATA=ROOT/'tests/mp2/multicomponent/data'
ENV=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
def run(name,ea,eb,ref,therm='',xyz='oxygen.xyz',method='Dirac-VWN'):
    w=WORK/name;w.mkdir();shutil.copy(DATA/'BASIS',w/'BASIS');shutil.copy(DATA/xyz,w/xyz)
    aux='AUX_BASIS GENERATED\n' if method!='Hartree-Fock' else ''
    (w/'job.inp').write_text(f'GEOMETRY XYZ {xyz}\nBASIS ELECTRON MINIMAL-MC-MP2\n{aux}GRID 75x302\nQUANTUM_HYDROGENS NONE\nGAS ELECTRON ALPHA {ea}\nGAS ELECTRON BETA {eb}\nSCF {method}\nREFERENCE {ref}\nTOLERANCE 1e-8\nMAX_CYCLES 100\n{therm}OUTPUT res\nEND\n')
    r=subprocess.run([str(EXE),'job.inp'],cwd=w,env=dict(ENV,AGAVE_BASIS=str(w/'BASIS')),text=True,capture_output=True,timeout=900)
    out=r.stdout+r.stderr
    return out
def energy(out):
    assert 'SCF FAILED' not in out,out[-1500:]
    return [float(m.group(1)) for m in re.finditer(r'^Energy: \d+ (\S+)',out,re.M)][-1]
def field(out,key): return float(re.search(key+r':\s*(\S+)',out).group(1))
# (a) T muy baja = ROKS, triplete
e0=energy(run('t0',5,3,'ROKS'))
cold=run('cold',5,3,'ROKS','MERMIN ON\nTEMPERATURE 20\n')
ec=energy(cold)
assert abs(ec-e0)<1e-7,(e0,ec)
print(f'O2 triplete: ROKS={e0:.9f} Mermin-ROKS(20K)={ec:.9f} dif={ec-e0:.2e}: PASS',flush=True)
# T finita: pi* degenerado fraccionario => roks = uks (phi a 1e-6), phi < e
def phi(out): return float(re.findall(r'^Energy: \d+ \S+ .*?\s(?:A|Omega)=(\S+)',out,re.M)[-1])
hot=run('hot',5,3,'ROKS','MERMIN ON\nTEMPERATURE 3000\n');hu=run('hot_u',5,3,'U','MERMIN ON\nTEMPERATURE 3000\n')
eh=energy(hot);assert phi(hot)<eh-1e-3,(phi(hot),eh)
assert abs(phi(hot)-phi(hu))<1e-6,(phi(hot),phi(hu))
print(f'O2 3000K: Phi ROKS={phi(hot):.9f} UKS={phi(hu):.9f}: PASS',flush=True)
# H2O+ doblete (roks != uks): T->0 reproduce roks
w0=energy(run('w0',5,4,'ROKS',xyz='water.xyz'));wc=energy(run('wc',5,4,'ROKS','MERMIN ON\nTEMPERATURE 20\n',xyz='water.xyz'))
assert abs(wc-w0)<1e-7,(w0,wc)
print(f'H2O+ doblete: ROKS={w0:.9f} Mermin-ROKS(20K)={wc:.9f} dif={wc-w0:.2e}: PASS',flush=True)
# (c) capa cerrada: ROKS = R con mermin
er=energy(run('r',4,4,'R','MERMIN ON\nTEMPERATURE 3000\n'));ek=energy(run('ro',4,4,'ROKS','MERMIN ON\nTEMPERATURE 3000\n'))
assert abs(er-ek)<1e-7,(er,ek)
print(f'capa cerrada 3000K: R={er:.9f} ROKS={ek:.9f}: PASS',flush=True)
# magnetizacion libre con capa abierta: error claro
fr=run('free',5,3,'ROKS','MERMIN ON\nTEMPERATURE 300\nSPIN_CONSTRAINT FREE\n')
assert 'FIXED magnetization' in fr or 'SCF FAILED' in fr,fr[-800:]
print('magnetizacion libre + capa abierta rechazada: PASS',flush=True)
