#!/usr/bin/env python3
"""Raman en H2 y H2O (Dirac-VWN): campo finito (RAMAN ON) contra deMon y reglas de simetria; ADPT contra FF.
H2: unico modo Sigma_g, polarizado, IR nulo. H2O: 2 a1 polarizados y 1 b2 despolarizado (rho=0.75)."""
import csv,math,os,subprocess,sys,tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
EXE=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch/agave_batch').resolve()
WORK=Path(tempfile.mkdtemp(prefix='agave-raman-'))
ENV=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',AGAVE_LANG='en')
r,t=0.976893645,0.5*105.248099*math.pi/180
H2O=[('O',0,0,0),('H',0,r*math.sin(t),r*math.cos(t)),('H',0,-r*math.sin(t),r*math.cos(t))]
H2=[('H',0,0,0),('H',0,0,0.765)]
def run(name,atoms,n,mode,grid='75x302',extra=''):
    w=WORK/name;w.mkdir();(w/'BASIS').write_bytes((ROOT/'tests/baseline/data/BASIS_ADPT').read_bytes())
    (w/'mol.xyz').write_text(f'{len(atoms)}\nx\n'+''.join(f'{a} {x:.10f} {y:.10f} {z:.10f}\n' for a,x,y,z in atoms))
    (w/'job.inp').write_text(f'GEOMETRY XYZ mol.xyz\nQUANTUM_HYDROGENS NONE\nBASIS ELECTRON DZVP\nAUX_BASIS GENERATED\nGRID {grid}\nGAS ELECTRON ALPHA {n}\nGAS ELECTRON BETA {n}\nSCF Dirac-VWN\nMAX_CYCLES 200\nFREQUENCY ON\nFREQ_MAX_FORCE 1\nRAMAN {mode}\n{extra}OUTPUT res\nEND\n')
    p=subprocess.run([str(EXE),'job.inp'],cwd=w,env=dict(ENV,AGAVE_BASIS=str(w/'BASIS')),text=True,capture_output=True,timeout=7000)
    f=w/'res_frequencies.csv'
    assert p.returncode==0 and f.exists() and 'RAMAN ACTIVITIES' in p.stdout and 'HESSIAN SCF: RESIDUAL_TOLERANCE 1.0e-0'+('9' if mode=='ON' else '7') in p.stdout,(name,(p.stdout+p.stderr)[-1500:])
    return [{k:float(v) for k,v in row.items()} for row in csv.DictReader(f.open()) if row['mode']!='zpe_Eh']
# tolerancias del SCF por defecto: el programa aprieta solo el residuo para derivar (sin eso b2 de H2O salia 34.9 y su IR 56.3)
bad=[]
def rep(name,v,ref,tol):
    ok=abs(v-ref)<=tol;print(f'{name} | {v:.4f} | {ref:.4f} | {v-ref:+.4f} | {"PASS" if ok else "FAIL"}',flush=True)
    if not ok:bad.append(name)
def show(tag,ms):
    for k,a in enumerate(ms):
        print(f'{tag} modo {k+1}: {a["frequency_cm-1"]:.1f} cm-1 IR {a["intensity_km_mol"]:.3f} Raman {a["raman_A4_amu"]:.3f} A4/amu rho_p {a["depol_p"]:.4f} rho_u {a["depol_u"]:.4f}')
def rules(tag,ms):
    for k,a in enumerate(ms):rep(f'{tag} {k+1} rho_u = 2rho/(1+rho)',a['depol_u'],2*a['depol_p']/(1+a['depol_p']),1e-4)
    if tag.startswith('H2O'):
        rep(f'{tag} modos',len(ms),3,0);rep(f'{tag} b2 (modo 3) rho_p',ms[2]['depol_p'],0.75,0.002)
        assert all(0<m['depol_p']<0.749 for m in ms[:2]) and all(m['raman_A4_amu']>0.1 for m in ms),ms
    else:
        rep(f'{tag} modos',len(ms),1,0);rep(f'{tag} IR nulo',ms[0]['intensity_km_mol'],0,0.01)
        assert ms[0]['raman_A4_amu']>1 and 0<ms[0]['depol_p']<0.749,ms
print('prueba | valor AGAVE | referencia | diferencia | resultado')
POOL=ThreadPoolExecutor(3)
FF={t:POOL.submit(run,t+'_ff',a,n,'ON') for t,a,n in (('H2',H2,1),('H2O',H2O,5))}
K='ADPT_KERNEL_RHO_MIN 1e-5\n'   # sin ella el alpha de ADPT salta con la geometria (H2: 48 en vez de 80)
AD={t:POOL.submit(run,t+'_adpt',a,n,'ADPT',g,K) for t,a,n,g in (('H2O',H2O,5,'75x302'),('H2',H2,1,'99x590'))}
FF['H2 fina']=POOL.submit(run,'H2_ff_fina',H2,1,'ON','99x590')
# (a) campo finito DZVP contra deMon 6.3.5 (FREQUENCY RAMAN, GEN-A2*, VWN, misma geometria)
for tag,atoms,n,ref in (('H2',H2,1,[75.7]),('H2O',H2O,5,[8.1,81.7,33.7])):
    ff=FF[tag].result();show(tag+' DZVP',ff);rules(tag+' DZVP',ff)
    for k,(a,d) in enumerate(zip(ff,ref)):   # b2 (k=2): 12%; su IR ya difiere 19%
        rep(f'{tag} {k+1} actividad vs deMon',a['raman_A4_amu'],d,(0.15 if k==2 else 0.01)*d+0.1)
# mismo programa con TOLERANCE 1e-10 y RESIDUAL_TOLERANCE 1e-9 en el .inp: IR y Raman de campo finito
for tag,ms in (('H2O defecto',FF['H2O']),('H2O defecto ADPT',AD['H2O'])):
    for k,(a,ir,ra) in enumerate(zip(ms.result(),(86.824,8.403,59.566),(8.121,82.519,38.223))):
        rep(f'{tag} {k+1} IR vs convergido',a['intensity_km_mol'],ir,0.002*ir)
        if tag=='H2O defecto':rep(f'{tag} {k+1} actividad vs convergido',a['raman_A4_amu'],ra,0.002*ra)
# (b) ADPT contra campo finito, DZVP. H2 en 99x590: con 75x302 los nodos de la densidad ajustada quitan ~4% al campo finito
for tag,ff,tol in (('H2O',FF['H2O'].result(),0.01),('H2',FF['H2 fina'].result(),0.03)):
    ad=AD[tag].result();show(tag+' ADPT',ad);rules(tag+' ADPT',ad)
    for k,(a,b) in enumerate(zip(ad,ff)):
        rep(f'{tag} {k+1} frecuencia ADPT vs FF (cm-1)',a['frequency_cm-1'],b['frequency_cm-1'],1.0)
        rep(f'{tag} {k+1} actividad ADPT vs FF',a['raman_A4_amu'],b['raman_A4_amu'],tol*b['raman_A4_amu'])
        rep(f'{tag} {k+1} rho_p ADPT vs FF',a['depol_p'],b['depol_p'],0.005)
assert not bad,bad
print('test_raman: PASS')
