#!/usr/bin/env python3
"""Genera diseno_gui/FEATURE_MAP.md desde el volcado de widgets de la GUI (AGAVE_DUMP_UI), offscreen.
Selector para el driver: el objectName si existe; si no, text:<texto del boton>."""
import json,os,re,shutil,subprocess,sys,tempfile
from collections import OrderedDict
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
GUI=ROOT/'src/build-gui/agave'
MC=ROOT/'tests/mp2/multicomponent/data'
w=Path(tempfile.mkdtemp(prefix='agave-featuremap-'))
for f in ('BASIS','water.xyz','water_hartree_baseline.inp'): shutil.copy(MC/f,w/f)
env=dict(os.environ,QT_QPA_PLATFORM='offscreen',AGAVE_LANG='en',AGAVE_BASIS=str(w/'BASIS'),AGAVE_SELFTEST_OPEN=str(w/'water_hartree_baseline.inp'),AGAVE_DUMP_UI=str(w/'ui.json'))
subprocess.run([str(GUI)],cwd=w,env=env,capture_output=True,timeout=120,check=True)
ui=json.load(open(w/'ui.json'))
INTER={'QPushButton','QToolButton','QLineEdit','QComboBox','QCheckBox','QRadioButton','QSpinBox','QDoubleSpinBox','QGroupBox','QPlainTextEdit'}
def interno(x): return x['name'].startswith('qt_') or '/QAbstractScrollArea' in x['path'] or x['class'].startswith('QComboBoxPrivate') or re.search(r'Q(Double)?SpinBox#?[^/]*/QLineEdit$',x['path'])
def seccion(x):
    p=[s for s in x['path'].split('/')[:-1] if '#' in s and not s.split('#')[1].startswith('qt_')]
    return p[-1].split('#')[1] if p else '(sin nombre)'
rows=[x for x in ui if x['class'] in INTER and not interno(x) and not (x['class']=='QGroupBox' and not x['text'])]
named=[x for x in rows if x['name']]
secs=OrderedDict()
for x in rows: secs.setdefault(seccion(x),[]).append(x)
out=['# Feature map de la GUI (generado)','',
 'Generado por `tests/gui/ui_to_featuremap.py` desde `AGAVE_DUMP_UI` con `water_hartree_baseline.inp`; no editar a mano.',
 'Selector del driver (`AGAVE_DRIVER`): el `objectName`, o `text:<texto>` si no tiene.','',
 f'Controles interactivos: {len(rows)}; con objectName: {len(named)} ({100*len(named)//max(len(rows),1)} %).','',
 '## Pestañas','']
for x in ui:
    if x['class']=='QTabBar' and x.get('tabs'):
        par=[s for s in x['path'].split('/')[:-1] if '#' in s or s.startswith('Win')]
        out.append(f"- {par[-1].split('#')[-1] if par else '(raiz)'}: "+' | '.join(x['tabs']))
out+=['','## Docks','']+[f"- {x['text']}" for x in ui if x['class']=='QDockWidget']+['','## Controles por sección','']
for s,xs in secs.items():
    lin=[]
    out+=[f'### {s}','','| selector | clase | texto / opciones | tooltip | habilitado |','|---|---|---|---|---|']
    for x in xs:
        sel=x['name'] or (f"text:{x['text']}" if x['text'] and x['class'] not in ('QLineEdit','QComboBox','QPlainTextEdit') else '(sin selector)')
        txt=(x['text'] if x['class']!='QComboBox' else ' / '.join(x.get('items',[])[:6])).replace('|','/')[:60]
        lin.append(f"| `{sel}` | {x['class']} | {txt} | {x['tooltip'][:50].replace('|','/')} | {'sí' if x['enabled'] else 'no'} |")
    out+=sorted(lin)+['']
Path(ROOT/'diseno_gui/FEATURE_MAP.md').write_text('\n'.join(out))
print(f'{len(rows)} controles, {len(named)} con objectName -> diseno_gui/FEATURE_MAP.md')
