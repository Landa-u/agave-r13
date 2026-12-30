#!/usr/bin/env python3
"""Recorrido GUI: los campos Response (Fukui, blandura) aparecen al terminar 'Calcular descriptores' (PENDIENTES: 'que falta para habilitar los campos Response').
Espera: justo despues de ConceptualCompute, la pestana Response de Rendering esta habilitada y lista FUKUI REMOVAL/ADDITION/AVERAGE/DUAL y SOFTNESS *;
no hace falta que el puntero vuelva a entrar en el dock.
Hoy: Response=0 (deshabilitada, vacia) hasta que llega un evento Enter a WinPlot; el ADPT no avisa que termino.
Causa probable: WinPlot::event (src/WinPlot.cpp:565, comentario 'Not every calculation tells this window when it ends') y ConceptualCompute (src/WinADPT.cpp) sin llamar RefreshFields."""
from recorrido_lib import *
r=Run('dft',[{'do':'tab','text':'ADPT'},{'do':'click','target':'ConceptualCompute'},{'do':'waitfor','target':'ConceptualStatus','contains':'Energías en eV','timeout':180000},{'do':'wait','ms':3000},{'do':'dump','file':'{W}/ui.json'}])
assert not r.failed(),r.failed()
ui=r.dump()
assert not [o for o in ui if o['name']=='CritMod' and o['shown'] and 'Fukui' in o['text'] and 'WinPlot' in o['path']],'la pregunta de Fukui sigue pidiendo ADPT'
lists=[o for o in ui if o['class']=='QListWidget' and 'WinPlot' in o['path'] and 'FUKUI DUAL' in o.get('items',[])]
names=lists[0]['items'] if lists else []
for want in ('FUKUI REMOVAL','FUKUI ADDITION','FUKUI AVERAGE','FUKUI DUAL','SOFTNESS REMOVAL','SOFTNESS ADDITION','SOFTNESS AVERAGE'):
    assert want in names,f'Response deberia listar {want} al terminar los descriptores; hay {names}'
print('response listed: PASS')
