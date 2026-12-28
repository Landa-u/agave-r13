#!/usr/bin/env python3
"""Recorrido GUI: abrir un .inp deja Na/Nb de la pagina de especie como el input, sin casilla PBC, y el umbral auxiliar 1e-08."""
from recorrido_lib import *
r=Run('hf',[{'do':'open','file':'{W}/job.inp'},{'do':'wait','ms':1200},{'do':'dump','file':'{W}/ui.json'}],boot=False)
assert not r.failed(),r.failed()
ui=r.dump()
el=[o for o in ui if o['class']=='QDoubleSpinBox' and 'WinSpecies' in o['path']]
assert [o.get('value') for o in el].count(5)==2,[o.get('value') for o in el]
assert not [o for o in ui if o['class']=='QCheckBox' and o.get('text')=='PBC' and o.get('visible')],'PBC visible'
assert any(o.get('text')=='1e-08' and 'AUX_METRIC' in o.get('name','') for o in ui),[o for o in ui if 'AUX_METRIC' in o.get('name','')]
print('spins, PBC y umbral: PASS')
