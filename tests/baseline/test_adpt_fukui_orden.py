#!/usr/bin/env python3
"""Un orbital suelto no depende del orden ni pisa HOMO/LUMO; el .agvchk sin estados (3 campos) abre."""
import os,re,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
EXE=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch/agave_batch').resolve()
WORK=Path(tempfile.mkdtemp(prefix='agave-fukui-orden-'))
def run(name,inp,files={}):
    w=WORK/name;w.mkdir();shutil.copy(ROOT/'tests/baseline/data/BASIS_ADPT',w/'BASIS');shutil.copy(ROOT/'tests/mp2/multicomponent/data/water.xyz',w/'water.xyz')
    for f,b in files.items(): (w/f).write_bytes(b)
    (w/'job.inp').write_text(inp)
    env=dict(os.environ,OMP_NUM_THREADS='2',AGAVE_BASIS=str(w/'BASIS'),AGAVE_NUCLEAR_BASIS=str(ROOT/'data/NUCLEAR_BASIS/PB45_AGAVE'))
    r=subprocess.run([str(EXE),'job.inp'],cwd=w,env=env,text=True,capture_output=True,timeout=600)
    assert r.returncode==0,(name,r.stdout[-600:],r.stderr[-600:])
    return w
def adpt(orbitals):
    return run('o_'+orbitals.replace(',','_'),f'GEOMETRY XYZ water.xyz\nBASIS ELECTRON DZVP\nAUX_BASIS GENERATED\nGRID 75x302\nGAS ELECTRON ALPHA 5\nGAS ELECTRON BETA 5\nSCF Dirac-VWN\nREFERENCE R\nTOLERANCE 1e-7\nADPT ON\nADPT_SPECIES ELECTRON\nADPT_SPIN ALPHA\nADPT_ORBITALS {orbitals}\nSAVE_ALL ON\nOUTPUT res\nEND\n')
def rows(w): return {(p[0],p[3]):float(p[5]) for p in (l.split(',') for l in (w/'res_adpt_fukui.csv').read_text().splitlines()[1:])}
alone,first,last=(rows(adpt(o)) for o in ('3','3,HOMO,LUMO','HOMO,LUMO,3'))
for k,v in alone.items():
    assert abs(first[k]-v)<1e-6 and abs(last[k]-v)<1e-6,(k,v,first[k],last[k])
def fields(w): return re.findall(rb'RESPONSEFIELDS [^\n]*\n',(w/'res.agvchk').read_bytes())
both,three=WORK/'o_3_HOMO_LUMO',WORK/'o_HOMO_LUMO_3'
assert fields(both)==fields(three) and fields(both),(fields(both),fields(three))
old=re.sub(rb'RESPONSEFIELDS (\d) (\d) 1 (\S+) \d \d \d\n',rb'RESPONSEFIELDS \1 \2 \3\n',(both/'res.agvchk').read_bytes())
run('viejo','RESTART old.agvchk\nOUTPUT res\nEND\n',{'old.agvchk':old})
print('adpt fukui orden y formato anterior: PASS')
