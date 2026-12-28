#!/usr/bin/env python3
"""Gate U1b: the file actions and the GEOMETRY row (former System band) in the real GUI, headless (Qt offscreen)."""
import entorno   # config propia
import os,re,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
GUI=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-gui/agave').resolve()
BATCH=Path(sys.argv[2] if len(sys.argv)>2 else ROOT/'src/build-batch/agave_batch').resolve()
if not GUI.exists(): print('SKIP: GUI binary not built:',GUI); sys.exit(0)
w=Path(tempfile.mkdtemp(prefix='agave-gui-band-'))
shutil.copy(ROOT/'tests/mp2/multicomponent/data/BASIS',w/'BASIS')
(w/'water.xyz').write_text('3\nwater\nO 0 0 0.1173\nH 0 0.7572 -0.4692\nH 0 -0.7572 -0.4692\n')
(w/'in.inp').write_text('GEOMETRY XYZ water.xyz\nBASIS ELECTRON MINIMAL-MC-MP2\nGAS ELECTRON ALPHA 5\nGAS ELECTRON BETA 5\nSCF Hartree-Fock\nOUTPUT res\nEND\n')
env=dict(os.environ,OMP_NUM_THREADS='1',QT_QPA_PLATFORM='offscreen',AGAVE_BASIS=str(w/'BASIS'),AGAVE_NUCLEAR_BASIS=str(ROOT/'data/NUCLEAR_BASIS/PB45_AGAVE'),
         AGAVE_SELFTEST_OPEN=str(w/'in.inp'),AGAVE_SELFTEST_BAND=str(w/'band.png'),AGAVE_SELFTEST_SAVE=str(w/'saved.inp'))
r=subprocess.run([str(GUI)],cwd=w,env=env,text=True,capture_output=True,timeout=300)
assert r.returncode==0,r.stderr[-800:]
b={m.group(1):m.group(2) for m in re.finditer(r'BAND (\S+) (.+)',r.stderr)}
assert 'BAND missing' not in r.stderr,r.stderr[-800:]                 # GEOMETRY row and Archivo actions of the menu bar
assert b['undo']=='3/3' and b['redo']=='2/2',b                      # undo restores the geometry, redo removes the atom again
print('Undo / redo geometry: PASS',flush=True)
assert b['axes-without-selection']=='0' and b['axes-distance']=='1' and b['axes-angle']=='2' and b['axes-replace']=='2',b
print('Fix distance / angle needs the right selection; the same coordinate is replaced, at most two: PASS',flush=True)
assert b['zmat']=='1' and b['cart']=='1' and b['palette']=='1 checked 1',b
print('Cartesian/Z-matrix toggle and the periodic-table popover: PASS',flush=True)
assert b['palette-before']=='0',b                                 # the periodic table starts closed
assert b['redo-cleared']=='1' and b['axes-pruned']=='2->1',b       # a new edit ends redo; the angle on the removed atom is dropped
assert b['status'].startswith('Aún no hay resultados'),b                  # CSV / save all need a run first
assert b['locked']=='1' and b['unlocked']=='1',b                   # GEOMETRY and the file actions are locked while an SCF runs
print('Redo ends on a new edit, invalid axes pruned, no results message, band locked during a run: PASS',flush=True)
saved=(w/'saved.inp').read_text()
assert re.search(r'(?m)^SCAN_DISTANCE 1 2 0\.95\d+ 0\.95\d+ 1$',saved) and 'SCAN_ANGLE' not in saved and 'OPT ON' in saved,saved   # the angle on the removed atom is gone
out=subprocess.run([str(BATCH),str(w/'saved.inp'),'--dump-state'],cwd=w,env=env,text=True,capture_output=True)
assert 'AGAVE INPUT ERROR' not in out.stdout+out.stderr and 'scan' in (out.stdout+out.stderr).lower(),(out.stdout+out.stderr)[-400:]
print('Fixed coordinates reach the .inp as SCAN lines the batch reads: PASS',flush=True)
assert (w/'band.png').stat().st_size>800
