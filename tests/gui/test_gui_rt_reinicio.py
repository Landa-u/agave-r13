#!/usr/bin/env python3
"""RT-ADFT en la GUI: Propagar prepara solo, y Reiniciar vuelve a la densidad del SCF (la traza se repite)."""
import sys; sys.path.insert(0,__file__.rsplit("/",1)[0])
import recorrido_lib as L
crit=lambda k,v:{'do':'set','target':'Crit_'+k,'value':v}
def click(t): return {'do':'click','target':t}
done={'do':'waitfor','target':'RtReady','contains':'Ready to propagate','timeout':180000}
def snap(n): return [done,{'do':'dump','file':'{W}/%s.json'%n}]
r=L.Run('dft',[crit('RT_TIMESTEP_AS','0.2'),crit('RT_STEPS','3'),{'do':'set','target':'RtField','value':'KICK'},
 click('RtStart'),*snap('a'),{'do':'dump','file':'{W}/idle.json'},click('RtSetup'),done,click('RtStart'),*snap('b'),{'do':'select','item':'INDUCED DENSITY'},{'do':'click','target':'PlotBuild','ms':5000,'modal_timeout':8000},
 # con una capa puesta, se redibuja durante la corrida
 {'do':'set','target':'RtRefresh','value':'1'},click('RtSetup'),done,click('RtStart'),done,
 # la ventana responde mientras propaga, y Detener corta
 crit('RT_STEPS','50'),click('RtSetup'),done,click('RtStart'),{'do':'dump','file':'{W}/mid.json'},click('RtStop'),*snap('c')],timeout=900)
assert not r.failed(),r.failed()
def steps(n): return r.widget('RTSteps',n)['items']
a,b=steps('a'),steps('b')
assert len(a)==3 and a==b,(a,b)
assert 'Ready' in r.widget('RtReady','a')['text'],r.widget('RtReady','a')
assert 'E₀' in r.widget('RtKickNote','a')['text']
assert 'Peaks' in r.widget('RtPeaks','a')['text'] or '8 steps' in r.widget('RtPeaks','a')['text'],r.widget('RtPeaks','a')   # el kappa visible se aplica
assert r.fields('INDUCED DENSITY') and max(abs(v) for v in r.fields('INDUCED DENSITY')[-1])>0,'sin densidad inducida'
assert r.widget('ScfGo','idle')['enabled'],'sigue bloqueado al terminar'
assert 'Propagating' in r.widget('RtReady','mid')['text'] and not r.widget('ScfGo','mid')['enabled'] and r.widget('RtStop','mid')['enabled'],'no responde o no bloquea'
assert len(steps('c'))<50 and r.widget('RtStart','c')['enabled'],'Detener no corto'
assert len(r.fields('INDUCED DENSITY'))>=4,r.fields('INDUCED DENSITY')   # 1 de Build + 3 en la corrida
print(a[0].strip()); print('RT: restart repeats the same trace: PASS')
