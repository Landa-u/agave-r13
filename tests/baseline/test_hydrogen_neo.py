#!/usr/bin/env python3
"""HYDROGEN (H cuantico, NEO): SCF HF/ADFT con y sin EPC17-2, y ADPT contra ocupacion fraccionaria del mismo SCF.
Objetivos: publicados (tests/referencias/neo_hydrogen_publicado.csv) y NEO independiente con densidad exacta
(pyscf 2.15.1, misma base cartesiana; ese codigo reproduce los publicados HCN/cc-pVDZ a 1e-9 y H2O/aug-pc-3 a 2e-7)."""
import csv,os,re,shutil,subprocess,sys;sys.path.insert(0,os.path.dirname(__file__))
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import adpt_util as u
w=Path(u.tmp('agave-neo-'))
HF=u.diatomic('H','F',0.917)
HCN=u.xyz([('H',0,0,0),('C',0,0,1.064),('N',0,0,2.220)])
def run(tag,geom,basis,method,na,nb,extra='',lib='BASIS_ADPT',occ=None,quantum='BASIS HYDROGEN PB4-D\nQUANTUM_HYDROGENS 1\n'):
    d=w/tag;d.mkdir();(d/'g.xyz').write_text(geom);shutil.copy(u.LIB.parent/lib,d/'BASIS')
    aux='' if method=='Hartree-Fock' else 'AUX_BASIS GENERATED\nGRID 75x302\n'
    (d/'job.inp').write_text(f'GEOMETRY XYZ g.xyz\nBASIS ELECTRON {basis}\n{quantum}{aux}GAS ELECTRON ALPHA {na}\nGAS ELECTRON BETA {nb}\nSCF {method}\nREFERENCE U\nTOLERANCE 2e-7\nRESIDUAL_TOLERANCE 1e-7\nMAX_CYCLES 100\n{extra}OUTPUT res\nEND\n')
    env=dict(os.environ,OMP_NUM_THREADS='2',AGAVE_BASIS=str(d/'BASIS'),AGAVE_LANG='en',AGAVE_NUCLEAR_BASIS=str(u.ROOT/'data/NUCLEAR_BASIS/PB45_AGAVE'))
    if occ: env['AGAVE_HYDROGEN_OCC']=occ
    r=subprocess.run([str(u.EXE),'job.inp'],cwd=d,env=env,text=True,capture_output=True,timeout=1500);out=r.stdout+r.stderr
    s=(d/'res_summary.txt').read_text()
    assert 'Certified final matrices: YES' in s,(tag,out[-800:])
    moe=[list(map(float,l.split()[1:])) for l in (d/'res.agvchk').read_text().split('\n') if l.startswith('MOE ')]
    t=list(csv.DictReader(open(d/'res_adpt.csv'))) if 'ADPT ON' in extra else []
    return float(re.search(r'Final energy: (\S+)',s).group(1)),moe,t
def ref(sistema,base):
    f=u.ROOT/'tests/referencias/neo_hydrogen_publicado.csv'
    r=[x for x in csv.DictReader(l for l in open(f) if l[0]!='#') if x['sistema']==sistema and x['base_electronica']==base and x['metodo']=='NEO-HF']
    return float(r[0]['valor'])
def cmp(n,a,b,tol):
    print(f'{n}: AGAVE {a:.8f} ref {b:.8f} dif {(a-b)*1e6:+.1f} uEh (tol {tol*1e6:g})',flush=True);assert abs(a-b)<tol,(n,a,b)
# neo-hf: la diferencia es la masa (1836.2 en AGAVE)
cmp('H 6-31G/PB4-D HF (publicado)',run('h',u.xyz([('H',0,0,0)]),'6-31G','Hartree-Fock',1,0,lib='BASIS_NEO')[0],ref('H','6-31G'),1e-6)
e=run('hcn',HCN,'CC-PVDZ','Hartree-Fock',7,7,lib='BASIS_NEO')[0]
print(f'HCN cc-pVDZ/PB4-D: publicado con d esfericas {ref("HCN","cc-pVDZ"):.8f}')
cmp('HCN cc-pVDZ cartesiana HF',e,-92.84420517549309,1e-6)
AD='ADPT ON\nADPT_SPECIES HYDROGEN\nADPT_ORBITALS HOMO\n';EPC='EPC EPC17-2\n'
J={'ks':(AD,None),'epc':(EPC,None),'q99':('','0.99')}
with ThreadPoolExecutor(2) as ex:
    r=dict(zip(J,ex.map(lambda k:run(k,HF,'DZVP','Dirac-VWN',5,5,J[k][0],occ=J[k][1]),J)))
# adft: la diferencia es el ajuste auxiliar (sin H cuantico ya es +43 uEh)
cmp('HF DZVP/PB4-D Dirac-VWN',r['ks'][0],-99.7837623799731,2e-4)
cmp('HF DZVP/PB4-D Dirac-VWN EPC17-2',r['epc'][0],-99.81192520482124,3e-4)
# adpt: eta_HH y eta_eH (hueco del H) contra d eps/dn hacia atras; el error de 1er orden con h=0.01 es ~0.4 %
row={x['fukui_species']:x for x in r['ks'][2]}
for n,sp,s,o in (('eta_HH','HYDROGEN',2,0),('eta_eH','ELECTRON',0,4)):
    v=float(row[sp]['eta_homo_alpha_Eh']);fd=(r['ks'][1][s][o]-r['q99'][1][s][o])/0.01
    print(f'{n}: ADPT {v:.6f} FD {fd:.6f} Eh',flush=True);assert abs(v-fd)<0.01*abs(fd),(n,v,fd)
# proton con K exacto: sin -K[dP] en la respuesta ADPT queda la autointeraccion (18.06 eV contra 7.77 en base minima)
P='BASIS PROTON PROTON-DZVP\nQUANTUM_HYDROGENS NONE\nGAS PROTON ALPHA %d\nGAS PROTON BETA 1\n'
O=u.xyz([('O',0,0,0)])
e1,_,t=run('p2',O,'DZVP','Dirac-VWN',5,5,AD.replace('HYDROGEN','PROTON'),quantum=P%1)
e0=run('p1',O,'DZVP','Dirac-VWN',5,5,quantum=P%0)[0]
a,d,k=float(t[0]['adpt_binding_eV']),(e0-e1)*u.HA,float(t[0]['koopmans_eV'])
print(f'remocion de un proton: ADPT {a:.4f} dSCF {d:.4f} Koopmans {k:.4f} eV')
assert abs(a-d)<0.02,(a,d)
shutil.rmtree(w);print('test_hydrogen_neo: PASS')
