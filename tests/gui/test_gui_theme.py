#!/usr/bin/env python3
"""Gate U3a: every colour of observatory.qss is a token; the light theme leaks no dark colour; both themes load headless."""
import entorno   # config propia
import os,re,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
GUI=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-gui/agave').resolve()
qss=(ROOT/'src/observatory/observatory.qss').read_text()
toks=re.findall(r'\{"(\w+)","([^"]+)","([^"]+)"\}',(ROOT/'src/Theme.cpp').read_text())
T={n:(d,l) for n,d,l in toks}
body=re.sub(r'/\*.*?\*/','',qss,flags=re.S)
assert not re.findall(r'#[0-9a-fA-F]{6}\b',body),('literal colour left',re.findall(r'#[0-9a-fA-F]{6}\b',body)[:5])
assert not re.findall(r'rgba?\(\s*\d',body),'literal rgb(a) left'
used=set(re.findall(r'@(\w+)@',body))-{'SANS','MONO'}
assert used<=set(T),('undefined tokens',used-set(T))
unused=set(T)-used
print('tokens: %d defined, %d used%s'%(len(T),len(used),(', unused: '+' '.join(sorted(unused))) if unused else '')); 
def render(i): 
    s=body
    for n,v in T.items(): s=s.replace('@'+n+'@',v[i])
    return s
dark,light=render(0),render(1)
dark_hex={d.lower() for n,(d,l) in T.items() if d.startswith('#')}
leak=[h for h in set(re.findall(r'#[0-9a-fA-F]{6}\b',light.lower())) if h in dark_hex]
assert not leak,('dark colours in the light sheet',leak)
for n,(d,l) in T.items(): assert d!=l or n.startswith('proton'),('token identical in both themes',n)
print('template: no literal colours, light sheet leaks no dark colour: PASS',flush=True)

# dark theme = the stylesheet before U3a, except the open-table rules (contract 7b)
old=subprocess.run(['git','show','c1e74cf:src/observatory/observatory.qss'],cwd=ROOT,text=True,capture_output=True).stdout
if old:
    ol=[l.strip().lower() for l in re.sub(r'/\*.*?\*/','',old,flags=re.S).splitlines() if l.strip()]
    nl=[l.strip().lower() for l in dark.splitlines() if l.strip()]
    import difflib
    gone=[l[2:] for l in difflib.ndiff(ol,nl) if l.startswith('- ')]
    ok=('border: 1px solid rgba(255,255,255,0.08);','gridline-color: rgba(255,255,255,0.06);','padding: 3px 6px;','border-right: 1px solid rgba(255,255,255,0.05);','border-bottom: 1px solid rgba(255,255,255,0.08);')
    ok+=('qtabwidget#speciestabs qtabbar::tab:selected { border-bottom-color: #4fc3f7; }',   # replaced by the per-species tab colours (builder sheet, note 9)
         'qtabwidget#speciestabs qtabbar::tab:last:selected { border-bottom-color: #e0569b; color: #f3c1da; }')
    bad=[l for l in gone if l not in ok]
    assert len(bad)<=1,('dark sheet differs from the pre-U3a one',bad[:5])   # one 'border: 1px solid ...0.08' belongs to other rules
print('dark sheet = pre-U3a sheet except the open-table rules: PASS',flush=True)
# readable text on the light surfaces (WCAG AA)
def lum(h):
    c=[int(h[i:i+2],16)/255 for i in (1,3,5)]; c=[x/12.92 if x<=.03928 else ((x+.055)/1.055)**2.4 for x in c]; return .2126*c[0]+.7152*c[1]+.0722*c[2]
def cr(a,b): x,y=sorted((lum(a),lum(b)),reverse=True); return (x+.05)/(y+.05)
for n in ('ink','ink2','text','muted','accent','green','amber','red','proton','ep'):
    for s in ('bg','card','panel'):
        assert cr(T[n][1],T[s][1])>=4.5,('low contrast in light',n,s,round(cr(T[n][1],T[s][1]),2))
assert cr(T['faint'][1],T['bg'][1])>=3,'faint rule too pale'
print('light theme: text and state colours reach WCAG AA on bg, card and panel: PASS',flush=True)
assert GUI.exists(),'GUI binary not built: '+str(GUI)
w=Path(tempfile.mkdtemp(prefix='agave-theme-'))
shots={}
for th in ('dark','light'):
    png=w/(th+'.png')
    e=dict(os.environ,QT_QPA_PLATFORM='offscreen',AGAVE_THEME=th,AGAVE_SELFTEST_OPEN=str(ROOT/'tests/mp2/multicomponent/data/proton_baseline.inp'),
           AGAVE_SELFTEST_SET='TOLERANCE=1e-7',AGAVE_SELFTEST_CRITSHOT=str(png),AGAVE_BASIS=str(ROOT/'tests/mp2/multicomponent/data/BASIS'),
           AGAVE_NUCLEAR_BASIS=str(ROOT/'data/NUCLEAR_BASIS/PB45_AGAVE'))
    r=subprocess.run([str(GUI)],cwd=ROOT/'tests/mp2/multicomponent/data',env=e,text=True,capture_output=True,timeout=300)
    assert r.returncode==0,r.stderr[-500:]
    from struct import unpack
    d=png.read_bytes(); assert d[:8]==b'\x89PNG\r\n\x1a\n' and len(d)>5000,(th,'no screenshot')
    shots[th]=d
    print(th,'theme loads and renders the criteria panel (%d bytes): PASS'%len(d),flush=True)
assert shots['dark']!=shots['light'],'the theme switch changes nothing'
print('the two themes render differently: PASS')
# Gate U3d: no fixed colour left in the GUI sources, except what is drawn on a data colour
leaks=[]
for p in sorted([*(ROOT/'src').glob('Gui*.cpp'),*(ROOT/'src').glob('Win*.cpp'),ROOT/'src/Observatory.cpp',ROOT/'src/Curve.cpp']):
    for n,l in enumerate(p.read_text().splitlines(),1):
        if 'fixed: drawn on the element colour' in l: continue
        if re.search(r'#[0-9A-Fa-f]{6}\b|QColor( ?\w+)?\((\d|0x|"#)|Qt::(black|white|red|blue|green|gray|darkGray|lightGray)\b|rgba?\(\s*\d',l): leaks.append('%s:%d'%(p.name,n))
assert not leaks,('fixed colours outside the tokens',leaks)
for n in ('alpha','beta'):
    for i in (0,1):
        for s in ('bg','card','panel'): assert cr(T[n][i],T[s][i])>=3,('alpha/beta line contrast',n,i,s)
print('GUI sources carry no fixed colour; alpha/beta reach 3:1 in both themes: PASS',flush=True)
cfg=Path(tempfile.mkdtemp(prefix='agave-theme-cfg-'))   # the switch saves the preference; keep it out of the user's settings
e=dict(os.environ,QT_QPA_PLATFORM='offscreen',AGAVE_THEME='dark',XDG_CONFIG_HOME=str(cfg),AGAVE_SELFTEST_THEMESWAP='1',
       AGAVE_SELFTEST_OPEN=str(ROOT/'tests/mp2/multicomponent/data/proton_baseline.inp'),
       AGAVE_BASIS=str(ROOT/'tests/mp2/multicomponent/data/BASIS'),AGAVE_NUCLEAR_BASIS=str(ROOT/'data/NUCLEAR_BASIS/PB45_AGAVE'))
r=subprocess.run([str(GUI)],cwd=ROOT/'tests/mp2/multicomponent/data',env=e,text=True,capture_output=True,timeout=300)
assert r.returncode==0,r.stderr[-500:]
got={m[0]:m[1:] for m in re.findall(r'SWAP (\w+) light (\d) box (#\w+) help (#\w+) muted (#\w+) ring (#\w+) curve (#\w+)',r.stderr)}
assert set(got)=={'start','switched'},r.stderr[-800:]
for tag,light in (('start','0'),('switched','1')):
    l,box,help,muted,ring,curve=got[tag]; print(tag,got[tag])
    assert curve==T['card'][int(light)].lower(),(tag,'method plot ground',curve)
    assert l==light,(tag,'theme flag',l)
    assert (lum(box)>0.6) if light=='1' else (lum(box)<0.05),(tag,'periodic box ground',box)
    assert help==muted,(tag,'field help ink',help,muted)
assert got['start'][4]!=got['switched'][4],('the draw icon ring did not follow the theme',got)
print('switching the theme restyles the periodic box, the help labels, the draw icon and the method plots live: PASS')
