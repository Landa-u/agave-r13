#!/usr/bin/env python3
"""Energia orbital (Green): G1PP-2 corre en su hilo, bloquea lo que usa y libera al terminar."""
import sys; sys.path.insert(0,__file__.rsplit("/",1)[0])
import recorrido_lib as L
r=L.Run('hf',[{'do':'set','target':'PropTheory','value':'G1PP-2'},{'do':'click','target':'PropEvaluate','ms':0},{'do':'dump','file':'{W}/corre.json'},
  {'do':'wait','ms':20000},{'do':'dump','file':'{W}/fin.json'}])
assert not r.failed(),r.failed()
assert not r.widget('ScfGo','corre')['enabled'] and not r.widget('PropEvaluate','corre')['enabled'],'no bloquea'
fin=str(r.widget('PropResult','fin'))
assert 'G1PP-2: ' in fin and 'Koopmans' in fin and 'Z = ' in fin,fin
assert r.widget('PropOrbitalMark','fin')['text']=='HOMO',r.widget('PropOrbitalMark','fin')
assert r.widget('ScfGo','fin')['enabled'] and r.widget('PropEvaluate','fin')['enabled'],'sigue bloqueado'
print('Green en hilo propio: PASS')
