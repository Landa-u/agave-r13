#!/usr/bin/env python3
"""G1PP diagonal multiespecie: los polos no dependen del orden de las especies, y alfa = beta en capa cerrada."""
import os,shutil,subprocess,sys
sys.path.insert(0,os.path.dirname(__file__))
import freq_util as u
D=u.build('gapp_especies')
DATA=u.ROOT/'tests/mp2/multicomponent/data'
for f in ('BASIS','oxygen.xyz'): shutil.copy(DATA/f,u.WORK/f)
cerrada=(DATA/'proton_baseline.inp').read_text()
abierta=(cerrada.replace('GAS ELECTRON BETA 4','GAS ELECTRON BETA 3').replace('GAS PROTON BETA 1','GAS PROTON BETA 0')
         .replace('SCF Hartree-Fock','SCF Hartree-Fock\nREFERENCE U'))
for name,text,n in (('abierta',abierta,28),('cerrada',cerrada,32)):
    (u.WORK/f'{name}.inp').write_text(text)
    p=subprocess.run([str(D),f'{name}.inp'],cwd=u.WORK,env=dict(os.environ,AGAVE_BASIS=str(u.WORK/'BASIS'),OMP_NUM_THREADS='1'),text=True,capture_output=True,timeout=300)
    R={}
    for l in p.stdout.splitlines():
        if l.startswith('POLE'):
            order,kind,spin,orb,m,ok,w,_=l.split()[1:]
            assert ok=='1',l
            R[order,kind,spin,orb,m]=float(w)
    assert len(R)==2*n,(len(R),p.stdout[-800:],p.stderr[-300:])
    d=max(abs(w-R[('1',)+k[1:]]) for k,w in R.items() if k[0]=='0')
    assert d<1e-8,(name,'orden',d)
    if name=='cerrada':
        s=max(abs(w-R[k[0],k[1],'1',k[3],k[4]]) for k,w in R.items() if k[2]=='0')
        assert s<1e-7,(name,'espin',s)
    print(f'gapp {name}: {n} polos, orden de especies {d:.1e} Eh: PASS',flush=True)
