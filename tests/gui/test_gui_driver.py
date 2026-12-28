#!/usr/bin/env python3
"""Driver de la GUI (AGAVE_DRIVER / AGAVE_DUMP_UI), headless (Qt offscreen): pasos ok, pasos fallidos y volcado de widgets."""
import entorno   # config propia
import json,os,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
GUI=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-gui/agave').resolve()
if not GUI.exists(): print('SKIP: binary not built:',GUI); sys.exit(0)
MC=ROOT/'tests/mp2/multicomponent/data'
w=Path(tempfile.mkdtemp(prefix='agave-gui-driver-'))
for f in ('BASIS','water.xyz','water_hartree_baseline.inp'): shutil.copy(MC/f,w/f)
env=dict(os.environ,QT_QPA_PLATFORM='offscreen',AGAVE_LANG='en',AGAVE_BASIS=str(w/'BASIS'))
def run(steps,timeout=120,**extra):
    (w/'s.json').write_text(json.dumps(steps))
    return subprocess.run([str(GUI)],cwd=w,env=dict(env,AGAVE_DRIVER=str(w/'s.json'),**extra),text=True,capture_output=True,timeout=timeout)
r=run([{'do':'open','file':str(w/'water_hartree_baseline.inp')},{'do':'tab','text':'ADPT'},{'do':'dock','text':'INPUT BUILDER'},
       {'do':'click','target':'text:Preview .inp'},{'do':'shot','file':str(w/'a.png')},{'do':'shot','target':'class:WinADPT','file':str(w/'b.png')},{'do':'dump','file':str(w/'ui.json')}])
steps=[l for l in r.stderr.splitlines() if l.startswith('DRIVER ')]
assert r.returncode==0 and len(steps)==7 and all(' ok' in l for l in steps),r.stderr[-600:]
assert (w/'a.png').stat().st_size>10000 and (w/'b.png').stat().st_size>5000
ui=json.load(open(w/'ui.json'))
tabs=[t for x in ui if x['class']=='QTabBar' for t in x.get('tabs',[])]
assert 'ADPT' in tabs and any(x['name']=='Crit_TOLERANCE' for x in ui),tabs
assert all(len(x['tabs_enabled'])==len(x['tabs']) for x in ui if x['class']=='QTabBar') and all('items' in x for x in ui if x['class']=='QListWidget')   # volcado: pestanas habilitadas, items visibles de listas
r=run([{'do':'click','target':'text:NoExiste'},{'do':'tab','text':'NoTab'},{'do':'set','target':'NoExiste','value':'1'},{'do':'bad'}])
bad=[l for l in r.stderr.splitlines() if l.startswith('DRIVER ') and 'FAIL' in l]
assert r.returncode==1 and len(bad)==4,r.stderr[-600:]
r=subprocess.run([str(GUI)],cwd=w,env=dict(env,AGAVE_DRIVER=str(w/'no.json')),text=True,capture_output=True,timeout=60)
assert r.returncode==2 and 'DRIVER ERROR' in r.stderr
# modal: sin orden el paso falla limpio (no cuelga); con orden se cierra y se captura
r=run([{'do':'click','target':'AdptOrbitalGo','modal_timeout':1000}],timeout=40)
assert r.returncode==1 and "modal 'ADPT' blocked" in r.stderr,r.stderr[-400:]
r=run([{'do':'click','target':'AdptOrbitalGo','modal':'accept','modal_delay':200,'modal_shot':str(w/'m.png')},{'do':'click','target':'AdptOrbitalGo','modal':'reject','modal_delay':200},
       {'do':'click','target':'text:Preview .inp','modal':'accept'}],timeout=40)
bad=[l for l in r.stderr.splitlines() if l.startswith('DRIVER ') and 'FAIL' in l]
assert r.returncode==1 and len(bad)==1 and 'no modal' in bad[0] and (w/'m.png').stat().st_size>1000,r.stderr[-600:]
# campos: checkpoint, combo que emite activated, seleccion en la lista del plot, captura con GL
BATCH=Path(sys.argv[2] if len(sys.argv)>2 else ROOT/'src/build-batch/agave_batch').resolve()
if not BATCH.exists(): print('SKIP fields: batch not built:',BATCH)
else:
    shutil.copy(MC/'oxygen.xyz',w/'oxygen.xyz')
    (w/'job.inp').write_text('GEOMETRY XYZ oxygen.xyz\nBASIS ELECTRON MINIMAL-MC-MP2\nSCF Hartree-Fock\nTOLERANCE 1e-8\nRESIDUAL_TOLERANCE 1e-5\nDENSITY_TOLERANCE 1e-4\nDIIS ON\nDAMPING ON\nMIXING 0.15\nMAX_CYCLES 120\nQUANTUM_HYDROGENS NONE\nGAS ELECTRON ALPHA 4\nGAS ELECTRON BETA 4\nREFERENCE R\nMP2 OFF\nOUTPUT result\nEND\n')
    b=subprocess.run([str(BATCH),'job.inp'],cwd=w,env=dict(env,OMP_NUM_THREADS='1'),text=True,capture_output=True,timeout=600)
    assert b.returncode==0 and (w/'result.agvchk').exists(),(b.stdout+b.stderr)[-400:]
    r=run([{'do':'open','file':str(w/'result.agvchk')},{'do':'select','item':'ORBITAL WAVEFUNCTION'},{'do':'set','target':'PlotOrbitalList','value':'LUMO'},{'do':'dump','file':str(w/'f.json')},
           {'do':'select','item':'PARTICLE DENSITY'},{'do':'click','target':'PlotBuild','ms':1500},{'do':'shot','target':'class:Viewer','file':str(w/'v.png')},
           {'do':'set','target':'PlotType','value':'Coloured plane'},{'do':'click','target':'PlotBuild','ms':1500},{'do':'dump','file':str(w/'g.json')},
           {'do':'select','item':'FUKUI DUAL'},{'do':'select','item':'NO EXISTE'}],timeout=120)
    bad=[l for l in r.stderr.splitlines() if l.startswith('DRIVER ') and 'FAIL' in l]
    assert r.returncode==1 and len(bad)==2 and 'hidden' in bad[0] and "no list item" in bad[1],r.stderr[-800:]
    spin=[x for x in json.load(open(w/'f.json')) if x['name']=='PlotOrbital']
    assert spin and spin[0]['value']==5,spin   # LUMO: el handler activated movio el selector de orbital
    assert [x for x in json.load(open(w/'g.json')) if x['name']=='PlotMin'][0]['value']>=0,'set PlotType no llego al plotter (activated(QString))'   # el rango del mapa sale del campo (densidad >= 0), no -1
    from PIL import Image
    im=Image.open(w/'v.png').convert('RGB'); cx,cy=im.size[0]//2,im.size[1]//2
    pr,pg,pb=im.getpixel((cx,cy))
    assert pb>150 and pr<60 and len(im.getcolors(1<<24))<5000,(pr,pg,pb,len(im.getcolors(1<<24)))   # superficie azul del GL, no negro ni ruido
print('GUI driver (modal, activated, select, captura GL): PASS')
print('GUI driver (pasos, fallos, volcado): PASS')
