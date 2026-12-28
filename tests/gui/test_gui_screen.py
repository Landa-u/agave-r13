#!/usr/bin/env python3
"""Gate 1366×768: on the smallest target screen no dock scrolls sideways, at start, on the SCF, OPT, Angular and Properties pages, and on each Telemetry tab (Qt offscreen)."""
import entorno   # config propia
import os,re,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
GUI=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-gui/agave').resolve()
if not GUI.exists(): print('SKIP: GUI binary not built:',GUI); sys.exit(0)
w=Path(tempfile.mkdtemp(prefix='agave-gui-screen-'))
data=ROOT/'tests/mp2/multicomponent/data'
env=dict(os.environ,OMP_NUM_THREADS='1',AGAVE_LANG='en',QT_QPA_PLATFORM='offscreen',XDG_CONFIG_HOME=str(w/'config'),   # no saved layout: Fit sizes the docks
         AGAVE_THEME='dark',AGAVE_BASIS=str(data/'BASIS'),AGAVE_NUCLEAR_BASIS=str(ROOT/'data/NUCLEAR_BASIS/PB45_AGAVE'),
         AGAVE_SELFTEST_OPEN=str(data/'proton_baseline.inp'),AGAVE_SELFTEST_SCREEN=str(w/'screen.png'))
r=subprocess.run([str(GUI)],cwd=data,env=env,text=True,capture_output=True,timeout=300)
assert r.returncode==0,r.stderr[-800:]
dock={m.group(1):(int(m.group(2)),int(m.group(3))) for m in re.finditer(r'SCREEN dock (\w+) (\d+)x(\d+)',r.stderr)}
assert set(dock)=={'DockInputBuilder','DockRendering','DockTelemetry'},dock
assert abs(dock['DockInputBuilder'][0]-1366*30//100)<=8 and abs(dock['DockRendering'][0]-1366*24//100)<=8,dock   # Fit runs at start (it was lost before show)
assert 110<=dock['DockTelemetry'][1]<=768*35//100,dock                                                          # one line of cards, at most 35 %
print('Start at 1366x768: docks at the Fit widths (%d, %d), Telemetry %d high: PASS'%(dock['DockInputBuilder'][0],dock['DockRendering'][0],dock['DockTelemetry'][1]),flush=True)
seen=re.findall(r'SCREEN scan (\S+)',r.stderr)
assert seen==['start']+['method:'+m for m in ('SCF','OPT','MD','Properties','Post-SCF','ADPT','Frequencies')]+['telemetry:'+t for t in ('SCF','Algorithm','Stability','OPT','MD','Angular','MP2','G1PP','RT')],seen
bars=[l for l in r.stderr.splitlines() if l.startswith('SCREEN hbar') or l.startswith('SCREEN wide')]
assert not bars,'\n'.join(bars[:20])
print('No horizontal scroll bar at start, on SCF/OPT/Angular/Properties/ADPT/Frequencies, on SCF/OPT/Angular/MP2/G1PP Telemetry: PASS',flush=True)
tb=re.search(r'SCREEN table (\d) (\d) pressed (\d) (\d)',r.stderr); assert tb and tb.groups()==('1','1','0','0'),tb and tb.groups()   # Stretch, no bar -> Interactive, bar as needed
print('A table spreads its columns with no bar; pressing a title lets them be dragged: PASS',flush=True)
mx=[int(x) for x in re.search(r'SCREEN maximized (\d+) (\d+)',r.stderr).groups()]; rs=[int(x) for x in re.search(r'SCREEN resized (\d+) (\d+)',r.stderr).groups()]
assert abs(mx[0]-1600*30//100)<=8 and abs(mx[1]-1600*24//100)<=8 and rs==mx,(mx,rs)   # Fit again on the first resize only
print('Fit runs again on the first resize of the shown window (the maximized size), not later: PASS',flush=True)
d=(w/'screen.png').read_bytes(); assert d[:8]==b'\x89PNG\r\n\x1a\n' and len(d)>5000,'no screenshot'
print('Screenshot:',w/'screen.png',flush=True)
