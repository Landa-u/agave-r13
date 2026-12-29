#!/usr/bin/env python3
"""RT-ADFT: tras propagar en la GUI, el .inp guardado lleva RTADFT ON y los parametros, y el batch propaga con el."""
import sys; sys.path.insert(0,__file__.rsplit("/",1)[0])
import os,re,subprocess
import recorrido_lib as L
BATCH=L.ROOT/'src/build-batch/agave_batch'
crit=lambda k,v:{'do':'set','target':'Crit_'+k,'value':v}
r=L.Run('dft',[crit('RT_TIMESTEP_AS','0.2'),crit('RT_STEPS','3'),crit('RT_INNER_MAX','40'),crit('RT_FOCK_TOLERANCE','1e-7'),crit('RT_ENERGY_TOLERANCE','1e-6'),
 {'do':'set','target':'RtField','value':'KICK'},{'do':'set','target':'RtKappa','value':'0.001'},{'do':'set','target':'RtAxis','value':'z'},
 {'do':'click','target':'RtSetup'},{'do':'waitfor','target':'RtReady','contains':'Ready to propagate','timeout':180000},{'do':'click','target':'RtStart'},{'do':'waitfor','target':'RtReady','contains':'Ready to propagate','timeout':180000},{'do':'dump','file':'{W}/a.json'},{'do':'save','file':'{W}/saved.inp'}])
assert not r.failed(),r.failed()
inp=(r.w/'saved.inp').read_text(); print(inp)
for k in ('RTADFT ON','RT_TIMESTEP_AS 0.2','RT_STEPS 3','RT_INNER_MAX 40','RT_FOCK_TOLERANCE 1e-7','RT_ENERGY_TOLERANCE 1e-6','RT_FIELD KICK 0 0 0.12'):
    assert re.search('(?m)^'+re.escape(k),inp),k
if not BATCH.exists(): print('SKIP: batch not built'); sys.exit(0)
b=subprocess.run([str(BATCH),'saved.inp'],cwd=r.w,env=dict(os.environ,AGAVE_BASIS=str(r.w/'BASIS'),OMP_NUM_THREADS='2'),text=True,capture_output=True,timeout=300)
rt=[l for l in (b.stdout+b.stderr).splitlines() if re.search(r'(?i)\brt\b|rt-adft|rtadft',l)]
print('\n'.join(rt[-15:]))
print('files:',sorted(p.name for p in r.w.iterdir()))
assert b.returncode==0,(b.returncode,b.stderr[-1500:])
assert 'field=KICK' in b.stdout+b.stderr and len([l for l in rt if l.startswith('RT STEP')])==3 and 'RT-ADFT STATUS: COMPLETED' in rt
print('RT: saved .inp propagates in batch: PASS')
