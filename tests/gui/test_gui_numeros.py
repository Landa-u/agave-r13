#!/usr/bin/env python3
"""Separador decimal de la GUI (Qt offscreen, LC_ALL=es_ES): todos los campos numéricos y el texto de la caja usan punto
(Grid 0.40, ISO, MIN, MAX) con AGAVE_LANG=en y con es (que sigue traducido). El texto sale del QLineEdit de cada QDoubleSpinBox en el volcado del driver."""
import entorno   # config propia
import json,os,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
GUI=Path(os.environ.get('AGAVE_GUI') or ROOT/'src/build-gui/agave').resolve()
if not GUI.exists(): print('SKIP: binary not built:',GUI); sys.exit(0)
if subprocess.run('locale -a | grep -qi "^es_ES.utf-\\?8$"',shell=True).returncode: print('SKIP: es_ES no instalado'); sys.exit(0)
MC=ROOT/'tests/mp2/multicomponent/data'
INP='GEOMETRY XYZ water.xyz\nBASIS ELECTRON MINIMAL-MC-MP2\nQUANTUM_HYDROGENS NONE\nGAS ELECTRON ALPHA 5\nGAS ELECTRON BETA 5\nSCF Hartree-Fock\nREFERENCE R\nTOLERANCE 1e-8\nOUTPUT res\nEND\n'

def texts(lang):
    w=Path(tempfile.mkdtemp(prefix='agave-gui-numeros-'))
    for f in ('BASIS','water.xyz'): shutil.copy(MC/f,w/f)
    (w/'job.inp').write_text(INP)
    (w/'s.json').write_text(json.dumps([{'do':'open','file':str(w/'job.inp')},{'do':'dump','file':str(w/'ui.json')}]))
    env=dict(os.environ,QT_QPA_PLATFORM='offscreen',AGAVE_LANG=lang,LC_ALL='es_ES.UTF-8',AGAVE_BASIS=str(w/'BASIS'),AGAVE_DRIVER=str(w/'s.json'))
    r=subprocess.run([str(GUI)],cwd=w,env=env,text=True,capture_output=True,timeout=120)
    assert r.returncode==0,r.stderr[-600:]
    ui=json.load(open(w/'ui.json')); shutil.rmtree(w,ignore_errors=True)
    box={}
    for o in ui:
        for n in ('PlotMesh','PlotIsoPositive','PlotMin','PlotMax','PlotStep'):
            if o['class']=='QLineEdit' and '#%s/'%n in o['path']: box[n]=o['text']
    info=[o['text'] for o in ui if o['name']=='BoxInfo']
    said=' '.join(o.get('text','') for o in ui)   # motivo sin scf: traducido solo en es, y no es "no system"
    assert ('corre el SCF' if lang=='es' else 'run the SCF first') in said,('motivo de campos no disponibles',lang)
    return box,info[0] if info else ''

for lang,dec in (('en','.'),('es','.')):
    box,info=texts(lang)
    assert set(box)=={'PlotMesh','PlotIsoPositive','PlotMin','PlotMax','PlotStep'},box
    bad={k:v for k,v in box.items() if dec not in v or ({'.':',',',':'.'}[dec] in v)}
    assert not bad,('AGAVE_LANG=%s: se esperaba "%s" como separador decimal'%(lang,dec),bad)
    assert 'bohr' in info and ('%s'%dec) in info.split('bohr')[0] and ({'.':',',',':'.'}[dec] not in info.split('bohr')[0]),(lang,info)
    print('AGAVE_LANG=%s con LC_ALL=es_ES: Grid %s y los demás campos, y la caja "%s": PASS'%(lang,box['PlotMesh'],info),flush=True)
