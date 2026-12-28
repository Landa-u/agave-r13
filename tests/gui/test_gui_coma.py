#!/usr/bin/env python3
"""La coma tecleada o pegada en un campo numerico es punto decimal (driver: teclas y Ctrl+V, sin setValue); en los de texto se queda."""
import entorno   # config propia
import json,os,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
GUI=Path(os.environ.get('AGAVE_GUI') or ROOT/'src/build-gui/agave').resolve()
if not GUI.exists(): print('SKIP: binary not built:',GUI); sys.exit(0)
MC=ROOT/'tests/mp2/multicomponent/data'
INP='GEOMETRY XYZ water.xyz\nBASIS ELECTRON MINIMAL-MC-MP2\nQUANTUM_HYDROGENS NONE\nGAS ELECTRON ALPHA 5\nGAS ELECTRON BETA 5\nSCF Hartree-Fock\nREFERENCE R\nOUTPUT res\nEND\n'

w=Path(tempfile.mkdtemp(prefix='agave-gui-coma-'))
for f in ('BASIS','water.xyz'): shutil.copy(MC/f,w/f)
(w/'job.inp').write_text(INP)
put=lambda do,target,value,**kw:dict(do=do,target=target,value=value,**kw)
steps=[{'do':'open','file':str(w/'job.inp')},{'do':'set','target':'PlotType','value':'Contours'},   # STEP solo vive en contornos
  put('type','PlotMesh','0,55'),put('paste','PlotStep','1,25'),
  put('type','Md_MD_TEMPERATURE','298,15'),put('paste','Md_MD_TIMESTEP','0,25'),put('type','Md_MD_VELOCITIES','a,b'),
  put('type','Crit_MD_DRIFT_FAIL','12,5'),put('paste','GeometryTable','1,5',row=0,col=2),
  {'do':'dump','file':str(w/'ui.json')},{'do':'save','file':str(w/'saved.inp')}]
(w/'s.json').write_text(json.dumps(steps))
env=dict(os.environ,QT_QPA_PLATFORM='offscreen',LC_ALL='es_ES.UTF-8',AGAVE_BASIS=str(w/'BASIS'),AGAVE_DRIVER=str(w/'s.json'))
r=subprocess.run([str(GUI)],cwd=w,env=env,text=True,capture_output=True,timeout=120)
assert r.returncode==0,r.stderr[-1500:]
ui=json.load(open(w/'ui.json'))
def of(name): return next(o for o in ui if o['name']==name)
for name,want in (('PlotMesh',0.55),('PlotStep',1.25)): assert abs(of(name)['value']-want)<1e-9,(name,of(name))
for name,want in (('Md_MD_TEMPERATURE','298.15'),('Md_MD_TIMESTEP','0.25'),('Md_MD_VELOCITIES','a,b'),('Crit_MD_DRIFT_FAIL','12.5')):
    assert of(name)['text']==want,(name,of(name)['text'])
x=(w/'saved_geometry.xyz').read_text().split('\n')[2].split()[1]
assert abs(float(x)-1.5)<1e-6,('geometry x',x)
shutil.rmtree(w,ignore_errors=True)
print('Coma tecleada y pegada = punto en spinbox, lineas numericas y tabla de geometria; texto intacto: PASS')
