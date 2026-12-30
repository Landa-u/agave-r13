#!/usr/bin/env python3
"""ADPT en la GUI solo reescribe el .agvchk si el estado es el que se abrio."""
import entorno   # config propia
import json,os,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
GUI=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-gui/agave').resolve()
BATCH=ROOT/'src/build-batch/agave_batch'
if not GUI.exists() or not BATCH.exists(): print('SKIP: binary not built'); sys.exit(0)
w=Path(tempfile.mkdtemp(prefix='agave-guardado-'))
shutil.copy(ROOT/'tests/baseline/data/BASIS_ADPT',w/'BASIS');shutil.copy(ROOT/'tests/mp2/multicomponent/data/water.xyz',w/'water.xyz')
(w/'job.inp').write_text('GEOMETRY XYZ water.xyz\nBASIS ELECTRON DZVP\nAUX_BASIS GENERATED\nGRID 75x302\nGAS ELECTRON ALPHA 5\nGAS ELECTRON BETA 5\nSCF Dirac-VWN\nREFERENCE R\nSAVE_ALL ON\nOUTPUT res\nEND\n')
env=dict(os.environ,OMP_NUM_THREADS='2',QT_QPA_PLATFORM='offscreen',AGAVE_BASIS=str(w/'BASIS'),AGAVE_NUCLEAR_BASIS=str(ROOT/'data/NUCLEAR_BASIS/PB45_AGAVE'))
subprocess.run([str(BATCH),'job.inp'],cwd=w,env=env,check=True,capture_output=True,timeout=600)
original=(w/'res.agvchk').read_bytes()
adpt=[{'do':'set','target':'AdptOrbital','value':'3'},{'do':'click','target':'AdptOrbitalGo'},{'do':'waitfor','target':'AdptOrbitalResult','contains':'ADPT =','timeout':180000},{'do':'wait','ms':500},{'do':'dump','file':str(w/'ui.json')}]
def run(steps):
    (w/'res.agvchk').write_bytes(original)
    (w/'s.json').write_text(json.dumps([{'do':'open','file':str(w/'res.agvchk')}]+steps+adpt))
    r=subprocess.run([str(GUI)],cwd=w,env=dict(env,AGAVE_DRIVER=str(w/'s.json')),capture_output=True,text=True,timeout=600)
    bad=[l for l in (r.stdout+r.stderr).splitlines() if l.startswith('DRIVER') and ' FAIL' in l]
    assert not bad,bad
    text=next(o['text'] for o in json.loads((w/'ui.json').read_text()) if o['name']=='AdptOrbitalResult')
    return text,(w/'res.agvchk').read_bytes()!=original
text,changed=run([])
assert changed and 'res.agvchk' in text,('el mismo calculo debe guardarse',changed,text)
text,changed=run([{'do':'click','target':'ScfSetup'},{'do':'click','target':'ScfGo'},{'do':'waitfor','target':'SCFStatus','contains':'SCF converged','timeout':180000}])
assert not changed,('otro calculo no debe pisar el archivo',text)
print('adpt guardado: PASS')
