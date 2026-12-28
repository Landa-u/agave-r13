#!/usr/bin/env python3
"""IRC de extremos distintos: HCN -> HNC desde su punto silla (HF/STO-3G); cada extremo cae en su propio minimo BFGS."""
import csv,math,os,re,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
EXE=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch/agave_batch').resolve()
BASIS=os.environ.get('AGAVE_BASIS') or str(ROOT.parents[1]/'Nagual/BASIS')
WORK=Path(tempfile.mkdtemp(prefix='agave-irc-hcn-'))
def run(name,xyz,extra,pairs):
    w=WORK/name;w.mkdir();(w/'m.xyz').write_text(xyz)
    (w/'job.inp').write_text(f'GEOMETRY XYZ m.xyz\nBASIS ELECTRON STO-3G\nQUANTUM_HYDROGENS NONE\nGAS ELECTRON ALPHA {pairs}\nGAS ELECTRON BETA {pairs}\nSCF Hartree-Fock\nREFERENCE R\nTOLERANCE 1e-8\n{extra}\nOUTPUT res\nEND\n')
    r=subprocess.run([str(EXE),'job.inp'],cwd=w,env=dict(os.environ,OMP_NUM_THREADS=os.environ.get('OMP_NUM_THREADS','2'),AGAVE_BASIS=BASIS),text=True,capture_output=True,timeout=2000)
    return w,r.stdout+r.stderr
# h en c de un lado y en n del otro, cada uno en su minimo BFGS
def hcn(*h): return '3\nh\nC 0 0 0\nN 0 0 1.17\nH %g %g %g\n'%h
emin={}
for name,h in (('HCN',(0.1,0,-1.05)),('HNC',(0.1,0,2.15))):
    _,out=run(name,hcn(*h),'OPT ON',7); assert 'OPT STATUS: CONVERGED' in out,out[-1500:]
    emin[name]=float(re.findall(r'OPT: cycle=\d+ E=(\S+)',out)[-1])
w,out=run('hcn',hcn(1.2,0,0.5),'OPT ON\nOPT_METHOD PRFO\nIRC ON\nIRC_STEP 0.4\nIRC_MAX 80',7)
assert 'IRC STATUS: COMPLETED' in out,out[-3000:]
rows=[{k:float(v) for k,v in r.items()} for r in csv.DictReader((w/'res_irc_path.csv').read_text().splitlines())]
text=(w/'res_irc_path.xyz').read_text().split('\n'); found={}
for r,i in ((rows[0],2),(rows[-1],len(text)-4)):
    c,n,h=([float(x) for x in l.split()[1:]] for l in text[i:i+3])
    found['HCN' if math.dist(h,c)<math.dist(h,n) else 'HNC']=r['energy_Eh']
assert len(found)==2 and all(-1e-6<found[k]-emin[k]<5e-4 for k in found),(found,emin)
print(f"HCN -> HNC: extremos {found['HCN']:.6f} y {found['HNC']:.6f} (BFGS {emin['HCN']:.6f} y {emin['HNC']:.6f}): PASS",flush=True)
