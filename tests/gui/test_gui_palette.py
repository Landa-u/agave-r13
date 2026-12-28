#!/usr/bin/env python3
"""Gate U3c-3a: palettes, colour of every field and the pair of each particle in the real GUI, headless (Qt offscreen).
Batch writes three .agvchk (closed shell, open shell, electrons plus a quantum proton); the GUI opens each one, colours
every listed field in Coloured Iso-Density and Coloured Plane, and drives the palette selectors through its own widgets."""
import entorno   # config propia
import os,re,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
GUI=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-gui/agave').resolve()
BATCH=Path(sys.argv[2] if len(sys.argv)>2 else ROOT/'src/build-batch/agave_batch').resolve()
if not GUI.exists() or not BATCH.exists(): print('SKIP: binaries not built:',GUI,BATCH); sys.exit(0)
MC=ROOT/'tests/mp2/multicomponent/data'
HEAD='GEOMETRY XYZ oxygen.xyz\nBASIS ELECTRON MINIMAL-MC-MP2\n'
TAIL='SCF Hartree-Fock\nTOLERANCE 1e-8\nRESIDUAL_TOLERANCE 1e-5\nDENSITY_TOLERANCE 1e-4\nDIIS ON\nDAMPING ON\nMIXING 0.15\nMAX_CYCLES 120\nQUANTUM_HYDROGENS NONE\n'
JOBS={'closed':HEAD+TAIL+'GAS ELECTRON ALPHA 4\nGAS ELECTRON BETA 4\nREFERENCE R\n',
      'open':HEAD+TAIL+'GAS ELECTRON ALPHA 5\nGAS ELECTRON BETA 3\nREFERENCE U\n',
      'proton':HEAD+'BASIS PROTON MINIMAL-MC-MP2\n'+TAIL+'GAS ELECTRON ALPHA 5\nGAS ELECTRON BETA 5\nGAS PROTON ALPHA 1\nGAS PROTON BETA 0\nREFERENCE U\n'}
NAMES=['Thermal','Blue','Red','Green','Viridis','Magma','Blue-white-red','Green-white-purple','Custom']

def run(case):
    w=Path(tempfile.mkdtemp(prefix=f'agave-gui-palette-{case}-'))
    for f in ('BASIS','oxygen.xyz'): shutil.copy(MC/f,w/f)
    (w/'job.inp').write_text(JOBS[case]+'MP2 OFF\nOUTPUT result\nEND\n')
    env=dict(os.environ,OMP_NUM_THREADS='1',AGAVE_BASIS=str(w/'BASIS'))
    b=subprocess.run([str(BATCH),'job.inp'],cwd=w,env=env,text=True,capture_output=True,timeout=600)
    assert b.returncode==0 and (w/'result.agvchk').exists(),(case,(b.stdout+b.stderr)[-800:])
    e=dict(env,QT_QPA_PLATFORM='offscreen',AGAVE_SELFTEST_OPEN=str(w/'job.inp'),AGAVE_SELFTEST_SAVE=str(w/'saved.inp'),AGAVE_SELFTEST_PALETTE=str(w/'result.agvchk'))
    if len(sys.argv)>3: e['AGAVE_SELFTEST_PALETTESHOT']=f'{sys.argv[3]}_{case}.png'
    r=subprocess.run([str(GUI)],cwd=w,env=e,text=True,capture_output=True,timeout=900)
    assert r.returncode==0,(case,r.stderr[-800:])
    lines=[l for l in r.stderr.splitlines() if l.startswith('PAL ')]
    if os.environ.get('PALETTE_DUMP'): print('\n'.join(lines))
    shutil.rmtree(w,ignore_errors=True)
    said={l.split(' | ')[0].split(' ',1)[1]:l.split(' | ')[2:] for l in lines if ' | ' in l}   # one text per layer
    plain={l.split()[1]:l.split(' ',2)[2] for l in lines if ' | ' not in l and len(l.split())>2 and l.split()[1] not in ('bar','built')}
    plain['icons']=[tuple(int(x)/255 for x in c.split(',')) for c in plain['icons'].split()]
    bars=[[tuple(float(x) for x in c.split(',')) for c in l.split()[3:]] for l in lines if l.startswith('PAL bar ')]
    built={(l.split()[2],l.split()[3]):l.split()[4] for l in lines if l.startswith('PAL built ')}
    return said,plain,bars,built

def get(layer,word): return re.search(rf' {word} (\S+)',layer).group(1)

R={case:run(case) for case in JOBS}
said,plain,bars,built=R['closed']
assert plain['read']=='1' and re.findall(r'\[([^\]]*)\]1',plain['names'])==NAMES and plain['names'].endswith('default Thermal'),plain['names']
assert len(bars)==9 and len({tuple(b) for b in bars})==9,bars
assert bars[0]==[(0,0,1),(0,1,0),(1,0,0)] and bars[6][1]==(1,1,1) and bars[7][1]==(1,1,1),bars   # Thermal is the map there was; the diverging ones are white at the middle
assert all(abs(a-b)<0.05 for icon,bar in zip(plain['icons'],bars) for a,b in zip(icon,bar[1])),(plain['icons'],bars)   # the icon is the bar
print('Nine palettes, each with its bar in the selector, all different; Thermal is the default and is the old blue-green-red map: PASS',flush=True)

for case,(_,_,_,b) in R.items():
    fields={f for _,f in b}
    assert len(fields)>=10 and set(b)=={(t,f) for t in ('iso','plane') for f in fields},(case,b)
    bad=[k for k,v in b.items() if v!='1' and (case,k)!=('proton',('iso','SPIN_DENSITY'))]   # zero everywhere: its own density has no isosurface
    assert not bad,(case,bad)
    assert {'ORBITAL_WAVEFUNCTION','PARTICLE_DENSITY','PAIR_DENSITY','KINETIC_ENERGY_DENSITY'}<=fields,(case,fields)
print('Every listed field builds a layer in Coloured Iso-Density and in Coloured Plane, in the three systems: PASS',flush=True)

assert [get(l,'rgb') for l in said['lobes']]==['1,0,0/0,0,1'],said['lobes']
lobes=R['proton'][0]['lobes']
assert [get(l,'rgb') for l in lobes]==['1,0,0/0,0,1','1,0,0/0,1,1'] and 'Proton' in lobes[1],lobes
print('Signed fields: the electron keeps red/blue, the proton takes red and its complement cyan: PASS',flush=True)

for case,(said,plain,_,_) in R.items():
    assert [(get(l,'palette'),get(l,'norm'),get(l,'drawn')) for l in said['plane']]==[('Thermal','0','Thermal/0')],(case,said['plane'])
    assert get(said['viridis'][0],'drawn')=='Viridis/0' and get(said['log'][0],'drawn')=='Viridis/2',(case,said['log'])
    assert plain['legend'].endswith('same-field 1') and plain['legend'].split()[0]=='0.992,0.906,0.145',(case,plain['legend'])   # the top of Viridis
    c=said['custom']
    assert get(c[0],'drawn')=='Viridis/2' and get(c[1],'drawn')=='Custom/2' and get(c[1],'chosen')=='1',(case,c)   # only the chosen layer
    assert get(c[1],'ends')=='1,1,0>0,0,0' and get(said['rebuilt'][1],'ends')=='1,1,0>0,0,0' and get(said['reopened'][1],'ends')=='1,1,0>0,0,0',(case,c)
    assert plain['buttons']=='1' and plain['chosen']=='Viridis / Signed log buttons 0',(case,plain)
    assert [get(l,'drawn') for l in said['rebuilt']]==['Viridis/2','Custom/2'],(case,said['rebuilt'])
print('The selectors retouch only the chosen layer without computing its field again, the legend follows, the two custom colours show only for Custom, and a rebuild keeps the map of each layer: PASS',flush=True)

for case,(said,plain,_,_) in R.items():
    assert plain['cells'].split()[0]=='29' and plain['cells'].endswith('saved 1') and plain['reread']=='1',(case,plain)
    assert [(get(l,'palette'),get(l,'norm'),get(l,'pending')) for l in said['reopened']]==[('Viridis','2','1'),('Custom','2','1')],(case,said['reopened'])
    assert get(said['computed'][0],'drawn')=='Viridis/2' and get(said['computed'][0],'pending')=='0',(case,said['computed'])
    assert [(get(l,'palette'),get(l,'norm')) for l in said['old']]==[('Thermal','0')],(case,said['old'])   # 19 cells load; 20 cells, a palette or normalization out of range and a custom colour that is not one do not
print('The recipe carries palette, normalization and custom colours through an .agvchk (29 cells); one of 19 cells loads as Thermal and linear; a wrong count or palette is refused: PASS',flush=True)
