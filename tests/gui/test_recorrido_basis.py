#!/usr/bin/env python3
"""Recorrido GUI: abrir un .inp deja en el combo Basis la base del input aunque no este en su lista fija."""
from recorrido_lib import *
r=Run('hf',[{'do':'open','file':'{W}/job.inp'},{'do':'dump','file':'{W}/ui.json'}],boot=False)
assert not r.failed(),r.failed()
ui=r.dump()
combos=[o for o in ui if o['class']=='QComboBox' and 'WinSpecies' in o['path'] and 'NONE' in o.get('items',[]) and 'DZVP' in o['items'] and 'STO-3G' in o['items']]   # el de electrones
assert combos and combos[0]['items'][combos[0]['current']]=='MINIMAL-MC-MP2',f"combo Basis: {combos[0]['items'][combos[0]['current']] if combos else 'no hallado'}, se esperaba MINIMAL-MC-MP2"
print('basis: PASS')
