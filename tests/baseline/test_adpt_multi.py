#!/usr/bin/env python3
"""ADPT multicomponente: signo q_i*q_j del acople entre especies (e-e+, e-HYDROGEN, e-PROTON) contra ocupacion
fraccionaria, y polarizabilidad de todas las particulas contra campo finito (Dirac-VWN; HYDROGEN tambien con EPC17-2)."""
import csv,os,re,shutil,subprocess,sys;sys.path.insert(0,os.path.dirname(__file__))
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import adpt_util as u
w=Path(u.tmp('agave-multi-'))
S={'e+':(u.diatomic('Li','H',1.606),'DZV','positron_lih.basis',2,'POSITRON',
         'QUANTUM_HYDROGENS NONE\nBASIS POSITRON DZV\nGAS POSITRON ALPHA %g\nGAS POSITRON BETA 0\n'),
   'HYDROGEN':(u.diatomic('H','F',0.917),'DZVP','BASIS_ADPT',5,'HYDROGEN','BASIS HYDROGEN PB4-D\nQUANTUM_HYDROGENS 1\n'),
   'EPC':(u.diatomic('H','F',0.917),'DZVP','BASIS_ADPT',5,'HYDROGEN','BASIS HYDROGEN PB4-D\nQUANTUM_HYDROGENS 1\nEPC EPC17-2\n'),
   'PROTON':(u.xyz([('O',0,0,0)]),'DZVP','BASIS_ADPT',5,'PROTON',
         'QUANTUM_HYDROGENS NONE\nBASIS PROTON PROTON-DZVP\nGAS PROTON ALPHA %g\nGAS PROTON BETA 1\n')}
def run(k,tag,q=1,adpt=False,field=None):
    geom,basis,lib,n,sp,quantum=S[k];d=w/(k+tag);d.mkdir();(d/'g.xyz').write_text(geom);shutil.copy(u.LIB.parent/lib,d/'BASIS')
    ad='ADPT ON\nADPT_SPECIES '+sp+'\nADPT_SPIN ALPHA\nADPT_ORBITALS HOMO\n'+('ADPT_POLARIZABILITY ON\n' if adpt else '') if adpt or field else ''
    (d/'job.inp').write_text(f'GEOMETRY XYZ g.xyz\nBASIS ELECTRON {basis}\n{quantum%q if '%' in quantum else quantum}AUX_BASIS GENERATED\nGRID 75x302\nGAS ELECTRON ALPHA {n}\nGAS ELECTRON BETA {n}\nSCF Dirac-VWN\nREFERENCE U\nTOLERANCE 2e-7\nRESIDUAL_TOLERANCE 1e-7\nMAX_CYCLES 150\n{ad}OUTPUT res\nEND\n')
    env=dict(os.environ,OMP_NUM_THREADS='2',AGAVE_BASIS=str(d/'BASIS'),AGAVE_LANG='en',AGAVE_NUCLEAR_BASIS=str(u.ROOT/'data/NUCLEAR_BASIS/PB45_AGAVE'))
    if sp=='HYDROGEN' and q<1: env['AGAVE_HYDROGEN_OCC']=str(q)
    if field: env['AGAVE_STATIC_FIELD']=field
    r=subprocess.run([str(u.EXE),'job.inp'],cwd=d,env=env,text=True,capture_output=True,timeout=1500);out=r.stdout+r.stderr
    assert 'Certified final matrices: YES' in (d/'res_summary.txt').read_text(),(k,tag,out[-800:])
    homo=[float(l.split()[n]) for l in open(d/'res.agvchk',errors='replace') if l.startswith('MOE ')][0]
    mu=sum(float(x) for x in re.findall(r'SPECIES DIPOLE \d+ \(a\.u\.\): \S+ \S+ (\S+)',out))
    row=list(csv.DictReader(open(d/'res_adpt.csv'))) if adpt else []
    a=re.search(r'ADPT polarizability.*xx=(\S+) yy=(\S+) zz=(\S+)',out)
    return homo,mu,row,[float(x) for x in a.groups()] if a else None
F=0.0005   # con 0.002 el termino cubico del positron difuso ya pesa 5 %
J=[(k,*a) for k in S for a in (('adpt',1,True),('dn',0.99),('p',1,k=='PROTON',f'0 0 {F}'),('m',1,False,f'0 0 {-F}'))]
with ThreadPoolExecutor(2) as ex: R={j[:2]:r for j,r in zip(J,ex.map(lambda j:run(*j),J))}
bad=[]
for k in S:
    a=R[k,'adpt'];v=float({x['fukui_species']:x for x in a[2]}['ELECTRON']['eta_homo_alpha_Eh'])
    fd=(a[0]-R[k,'dn'][0])/0.01;ff=(R[k,'p'][1]-R[k,'m'][1])/(2*F)
    # O+2p rompe la simetria esferica y el campo gira el eje: se compara la respuesta del estado con campo
    al,tol=(R[k,'p'][3],0.005) if k=='PROTON' else (a[3],0.02)
    print(f'{k}: d eps_e/dn ADPT {v:.6f} FD {fd:.6f} Eh; alpha ADPT {al} zz FF {ff:.4f}',flush=True)
    if abs(v-fd)>0.01*abs(fd) or abs(al[2]-ff)>tol*abs(ff): bad.append(k)
    # molecula lineal en z: xx=yy. con R^T R en la inversion daba 2.891 y 2.843 (hf) y basura con epc
    if k!='PROTON' and abs(a[3][0]-a[3][1])>1e-3*a[3][1]: bad.append(k+' xx!=yy')
assert not bad,bad
shutil.rmtree(w);print('test_adpt_multi: PASS')
