#!/usr/bin/env python3
"""IRC en batch: desde el TS plano de la inversion de NH3 baja en ambos sentidos a los dos minimos (imagenes especulares),
con la energia del minimo BFGS y sin subir nunca; un minimo no se acepta como punto de partida."""
import csv,os,re,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
EXE=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch/agave_batch').resolve()
BASIS=os.environ.get('AGAVE_BASIS') or str(ROOT.parents[1]/'Nagual/BASIS')
WORK=Path(tempfile.mkdtemp(prefix='agave-irc-'))
def nh3(z,h): return f'4\nn\nN 0 0 {z}\nH 0 0.95 {h}\nH 0.823 -0.475 {h}\nH -0.823 -0.475 {h}\n'
def run(name,xyz,extra):
    w=WORK/name;w.mkdir();(w/'m.xyz').write_text(xyz)
    (w/'job.inp').write_text(f'GEOMETRY XYZ m.xyz\nBASIS ELECTRON STO-3G\nQUANTUM_HYDROGENS NONE\nGAS ELECTRON ALPHA 5\nGAS ELECTRON BETA 5\nSCF Hartree-Fock\nREFERENCE R\nTOLERANCE 1e-8\n{extra}\nOUTPUT res\nEND\n')
    r=subprocess.run([str(EXE),'job.inp'],cwd=w,env=dict(os.environ,OMP_NUM_THREADS=os.environ.get('OMP_NUM_THREADS','2'),AGAVE_BASIS=BASIS),text=True,capture_output=True,timeout=2000)
    return w,r.stdout+r.stderr
def height(frame):   # N sobre el plano de los tres H, con signo
    p=[[float(x) for x in l.split()[1:]] for l in frame]
    a,b,c=([p[i][k]-p[1][k] for k in range(3)] for i in (2,3,0))
    n=[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]
    return sum(x*y for x,y in zip(n,c))/sum(x*x for x in n)**0.5
_,out=run('min',nh3(0.11,-0.26),'OPT ON\nOPT_METHOD BFGS')
assert 'OPT STATUS: CONVERGED' in out,out[-1500:]
emin=float(re.findall(r'OPT: cycle=\d+ E=(\S+)',out)[-1])
w,out=run('irc',nh3(0.0,0.0),'OPT ON\nOPT_METHOD PRFO\nIRC ON')
assert 'IRC STATUS: COMPLETED' in out,out[-3000:]
rows=[{k:float(v) for k,v in r.items()} for r in csv.DictReader((w/'res_irc_path.csv').read_text().splitlines())]
ts=max(range(len(rows)),key=lambda i:rows[i]['energy_Eh'])
assert rows[ts]['s']==0 and 0<ts<len(rows)-1,(ts,len(rows))
for side in (rows[ts::-1],rows[ts:]):
    assert all(b['energy_Eh']<=a['energy_Eh']+1e-7 for a,b in zip(side,side[1:])),[r['energy_Eh'] for r in side]
ends=[rows[0]['energy_Eh'],rows[-1]['energy_Eh']]
assert all(abs(e-emin)<2e-5 for e in ends),(ends,emin)
text=(w/'res_irc_path.xyz').read_text().split('\n')
frames=[text[i+2:i+6] for i in range(0,len(text)-1,6)]
assert len(frames)==len(rows)
# centro de masa fijo y el primer paso baja lambda*s^2/2: la base interna es ortonormal
com=[[sum((14.00674 if l[0]=='N' else 1.00794)*float(l.split()[k]) for l in fr) for k in (1,2,3)] for fr in frames]
assert max(abs(c[k]-com[0][k]) for c in com for k in range(3))<1e-3,com
lam,step=map(float,re.search(r'IRC: TS .*eigenvalue=(\S+) step=(\S+)',out).groups())
for side in (rows[ts-1],rows[ts+1]):
    assert abs((side['energy_Eh']-rows[ts]['energy_Eh'])/(0.5*lam*step**2)-1)<0.05,(side,lam)
h=[height(frames[0]),height(frames[-1])]
assert h[0]*h[1]<0 and min(map(abs,h))>0.3 and abs(abs(h[0])-abs(h[1]))<0.02,h
print(f"TS {rows[ts]['energy_Eh']:.8f}, minimos {ends[0]:.8f} {ends[1]:.8f} (BFGS {emin:.8f}), N a {h[0]:+.4f} {h[1]:+.4f} A: PASS",flush=True)
print(f'barrera {(rows[ts]["energy_Eh"]-emin)*1000:.3f} mEh, s de {rows[0]["s"]:.2f} a {rows[-1]["s"]:.2f}, {len(rows)} puntos: PASS')
_,out=run('wrong',nh3(0.11,-0.26),'IRC ON')
assert 'IRC STATUS: STOPPED' in out and 'exactly one negative eigenvalue' in out,out[-1500:]
print('IRC desde un minimo: rechazado: PASS',flush=True)
