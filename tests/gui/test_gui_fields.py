#!/usr/bin/env python3
"""Gate U3c-2: the Rendering field subsections and selectors in the real GUI, headless (Qt offscreen).
Batch writes three .agvchk (closed shell, open shell, electrons plus a quantum proton); the GUI opens each one and
reports which fields each subsection lists and which selectors each field leaves, driven through its own widgets."""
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

def run(case):
    w=Path(tempfile.mkdtemp(prefix=f'agave-gui-fields-{case}-'))
    for f in ('BASIS','oxygen.xyz'): shutil.copy(MC/f,w/f)
    (w/'job.inp').write_text(JOBS[case]+'MP2 OFF\nOUTPUT result\nEND\n')
    env=dict(os.environ,OMP_NUM_THREADS='1',AGAVE_BASIS=str(w/'BASIS'))
    b=subprocess.run([str(BATCH),'job.inp'],cwd=w,env=env,text=True,capture_output=True,timeout=600)
    assert b.returncode==0 and (w/'result.agvchk').exists(),(case,(b.stdout+b.stderr)[-800:])
    e=dict(env,QT_QPA_PLATFORM='offscreen',AGAVE_SELFTEST_OPEN=str(w/'job.inp'),AGAVE_SELFTEST_SAVE=str(w/'saved.inp'),AGAVE_SELFTEST_FIELDS=str(w/'result.agvchk'))
    if len(sys.argv)>3: e['AGAVE_SELFTEST_FIELDSHOT']=f'{sys.argv[3]}_{case}.png'
    r=subprocess.run([str(GUI)],cwd=w,env=e,text=True,capture_output=True,timeout=600)
    assert r.returncode==0,(case,r.stderr[-800:])
    lines=[l for l in r.stderr.splitlines() if l.startswith('FLD ')]
    if os.environ.get('FIELDS_DUMP'): print('\n'.join(lines))
    S={}
    for l in lines:
        p=l.split(' | ')
        if len(p)<6: continue
        d=dict(x.split(' ',1) for x in p[1:])
        d['tabs']={t.split('=')[0]:(t.split('=')[1].split(':')[0],[f for f in t.split(':',1)[1].split(',') if f]) for t in d['tabs'].split(';')}
        for k in ('particle','channel','reference'):
            shown,rest=d[k].split(':',1);items,current=rest.rsplit('@',1);d[k]=(shown,[x for x in items.split(',') if x],current)
        S[p[0].split(' ',1)[1]]=d
    plain={l.split()[1]:l.split(' ',2)[2] for l in lines if ' | ' not in l and len(l.split())>2}
    plain['built']={l.split()[2]:l.split()[3] for l in lines if l.startswith('FLD built ')}
    layers=next(l for l in lines if l.startswith('FLD layers'))
    shutil.rmtree(w,ignore_errors=True)
    return S,plain,layers

def fields(d): return [f for _,(on,names) in d['tabs'].items() for f in names]
ORDER=['Where does it react?','Where are the particles?','What shape is each orbital?','How do they move?',
       'How do they respond to a perturbation?','What potential do they feel?']
FUKUI,DENSITIES,ORBITALS,KINETIC,RESPONSE,POTENTIALS=ORDER

C,plainC,layersC=run('closed')
assert plainC['read']=='1',plainC
s=C['start']
assert list(s['tabs'])==ORDER and fields(s)==[] and all(on=='0' for on,_ in s['tabs'].values()) and s['field']=='-',s
print('Six questions; with no basis and no density nothing is listed and every question is empty: PASS',flush=True)

L=C['loaded']['tabs']
assert L[ORBITALS]==('1',['GTO WAVEFUNCTION','GTO DENSITY','ORBITAL WAVEFUNCTION','ORBITAL DENSITY']),L
assert L[DENSITIES]==('1',['PARTICLE DENSITY','QUANTUM CHARGE DENSITY','OPPOSITE SPIN CONTACT','PAIR DENSITY','FERMI HOLE']),L   # no SPIN DENSITY: it is zero
assert L[KINETIC]==('1',['WEIZSAECKER KINETIC DENSITY','PAULI KINETIC DENSITY','KINETIC ENERGY DENSITY']) and L[RESPONSE]==L[FUKUI]==('0',[]),L
assert not any(f.startswith(('EPC','XC')) for f in L[POTENTIALS][1]),L   # Hartree-Fock: no fitted density, no EPC
for name,d in C.items():
    if name.startswith('pick:'): assert d['particle'][0]=='0' and d['channel'][0]=='0',(name,d)   # only electrons, restricted: neither selector
assert C['pick:PARTICLE_DENSITY']['channel'][1:]==(['Total'],'Total') and C['pick:ORBITAL_WAVEFUNCTION']['channel'][1:]==(['Alpha'],'Alpha'),C
print('Closed shell: no spin density, no Response, no particle or channel selector on any field: PASS',flush=True)

o=C['pick:ORBITAL_WAVEFUNCTION']['orbital'];g=C['pick:GTO_WAVEFUNCTION']
m=re.fullmatch(r'1:(\d+)@(\d+) · HOMO · (-?\d+\.\d{6}) Eh · 2\.00',o)
assert m and int(m.group(2))==4 and int(m.group(1))==5 and C['pick:ORBITAL_WAVEFUNCTION']['number'].startswith('0:'),o   # 4 doubly occupied of 5
assert g['orbital'].startswith('0:0@') and g['number'].startswith('1:'),g   # a basis function has no energy: the number stays
p=C['pick:PAIR_DENSITY'];assert p['reference']==('1',['O1'],'O1') and C['pick:PARTICLE_DENSITY']['reference'][0]=='0',p
print('Orbital list opens at the HOMO with energy and occupation, GTO keeps the number, reference atom as a list only for pair fields:',o,'PASS',flush=True)

assert C['chosen']['field']=='ORBITAL WAVEFUNCTION' and C['chosen']['orbital'].split('@')[1].startswith('1 · '),C['chosen']
assert 'Orbital wavefunction · Electron · Alpha · 1' in layersC and 'Particle density · Electron · Total' in layersC,layersC
print('Layers built from the list keep their recipe names and load back into the selectors: PASS',flush=True)

O,plainO,_=run('open')
L=O['loaded']['tabs']
assert 'SPIN DENSITY' in L[DENSITIES][1],L
assert O['pick:PARTICLE_DENSITY']['channel']==('1',['Total','Alpha','Beta','Spin difference'],'Total'),O['pick:PARTICLE_DENSITY']
assert O['pick:ORBITAL_WAVEFUNCTION']['channel']==('1',['Alpha','Beta'],'Alpha'),O['pick:ORBITAL_WAVEFUNCTION']
assert O['pick:SPIN_DENSITY']['channel']==('0',['Spin difference'],'Spin difference') and O['pick:PAULI_KINETIC_DENSITY']['channel'][0]=='0',O
assert all(d['particle'][0]=='0' for n,d in O.items() if n.startswith('pick:'))
a=O['pick:ORBITAL_WAVEFUNCTION']['orbital'];b=O['beta'];e=O['entered']
assert re.search(r'@5 · HOMO · .* · 1\.00$',a),a   # 5 alpha electrons
assert b['channel'][2]=='Beta' and re.search(r'@2 · .* · 1\.00$',b['orbital']) and ' · HOMO−1 · ' in b['orbital'],b   # number kept; 3 beta electrons
assert e['channel'][2]=='Alpha' and '@5 · HOMO · ' in e['orbital'],e
print('Open shell: four channels for densities, Alpha/Beta for orbitals, forced channel hidden; the orbital number survives a channel change and entering goes to Alpha and the HOMO: PASS',flush=True)

P,plainP,_=run('proton')
d=P['pick:PARTICLE_DENSITY'];q=P['pick:PARTICLE_DENSITY:Proton']
assert d['particle']==('1',['Electron','Proton'],'Electron') and d['channel'][1]==['Total','Alpha','Beta','Spin difference'],d
assert q['particle'][2]=='Proton' and 'Beta' not in q['channel'][1],q   # one alpha proton: its beta channel is empty
assert P['pick:QUANTUM_CHARGE_DENSITY']['particle'][0]=='0' and P['pick:QUANTUM_CHARGE_DENSITY']['channel'][0]=='0',P['pick:QUANTUM_CHARGE_DENSITY']
assert re.search(r'1:\d+@1 · HOMO · ',P['pick:ORBITAL_WAVEFUNCTION:Proton']['orbital']),P['pick:ORBITAL_WAVEFUNCTION:Proton']
assert not any(f.startswith('EPC') for f in fields(P['loaded'])) and P['loaded']['tabs'][RESPONSE][0]=='0',P['loaded']['tabs']
print('Electrons and a quantum proton: particle selector with the two species, hidden for a field of the whole system; the proton has its own channels and orbitals: PASS',flush=True)

S={'closed':C,'open':O,'proton':P}
for case,plain in (('closed',plainC),('open',plainO),('proton',plainP)):
    eyes=re.findall(r'(\d)\[([^\]]*)\]',plain['eyes'])
    assert [x[0] for x in eyes]==['1','0','0','0','1'] and 'Fukui' in eyes[1][1] and 'Sideways' in eyes[2][1] and 'orbital 400' in eyes[3][1],(case,eyes)
    listed=[f.replace(' ','_') for f in fields(S[case]['loaded'])]
    assert sorted(plain['built'])==sorted(listed) and all(v=='1' for f,v in plain['built'].items() if (case,f)!=('proton','SPIN_DENSITY')),(case,plain['built'])   # 5 alpha, 5 beta electrons, unrestricted: listed, and zero everywhere
print('Every listed field builds a layer; a saved layer the loaded calculation cannot give (field, channel, orbital number) stays listed with its eye disabled and the reason, and an old channel a field never read still loads: PASS',flush=True)
