#!/usr/bin/env python3
"""Gate C1: DELTA_SCF on the quantum proton species (one extra SCF per final sector)."""
import csv,os,re,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
EXE=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch/agave_batch').resolve()
WORK=Path(tempfile.mkdtemp(prefix='agave-delta-scf-'))
DATA=ROOT/'tests/mp2/multicomponent/data'
ENV=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',AGAVE_NUCLEAR_BASIS=str(ROOT/'data/NUCLEAR_BASIS/PB45_AGAVE'))
BASE=(DATA/'proton_baseline.inp').read_text()   # O + 8 electrons + 1 alpha and 1 beta quantum proton

def run(name,extra,geometry=None,replace=None):
    w=WORK/name;w.mkdir()
    shutil.copy(DATA/'BASIS',w/'BASIS');shutil.copy(DATA/'oxygen.xyz',w/'oxygen.xyz')
    text=BASE if replace is None else replace
    (w/'job.inp').write_text(text.replace('OUTPUT proton_baseline',extra+'\nOUTPUT res'))
    r=subprocess.run([str(EXE),'job.inp'],cwd=w,env=dict(ENV,AGAVE_BASIS=str(w/'BASIS')),text=True,capture_output=True,timeout=900)
    return w,r.stdout+r.stderr
def table(w,name='res_delta_scf.csv'): return list(csv.DictReader((w/name).read_text().splitlines()))
def final_energy(w): return float(re.search(r'Final energy\s*:\s*(\S+)',(w/'res_summary.txt').read_text()).group(1))

# REMOVE both spins: Na==Nb, so BETA is the spin inversion of ALPHA and is not recomputed.
w,out=run('remove','DELTA_SCF ON\nDELTA_SCF_PROCESS REMOVE')
assert 'DELTA_SCF: 2 final sectors' in out,out[-2000:]
rows={r['spin']:r for r in table(w)}
a,b=rows['ALPHA'],rows['BETA']
assert a['status']=='CONVERGED' and a['converged']=='1',a
assert b['status']=='EQUIVALENT_TO_ALPHA' and b['delta_e']==a['delta_e']
assert (a['n_alpha_final'],a['n_beta_final'])==('0','1') and (b['n_alpha_final'],b['n_beta_final'])==('1','0')
assert abs(float(a['delta_e'])-(float(a['e_final'])-float(a['e_initial'])))<1e-12
assert a['named_quantity']=='removal(dE)' and abs(float(a['named_energy'])-float(a['delta_e']))<1e-12
assert abs(float(a['s2_actual'])-0.75)<1e-6      # one proton is a pure doublet; a stale species pointer gave 0
# the archive and the summary describe the initial state again after the extra SCFs
assert abs(final_energy(w)-float(a['e_initial']))<1e-8
cert=list(csv.DictReader((w/'res.certification.csv').read_text().splitlines()[1:]))
assert any(r['criterion'].startswith('delta_scf.') for r in cert)
print('DELTA_SCF REMOVE: sector, spin-inversion copy, <S^2>, initial state restored, certification rows: PASS',flush=True)

# ADD alpha: the sector (2,1) converges, and its energy is published only because it converged.
w,out=run('add','DELTA_SCF ON\nDELTA_SCF_PROCESS ADD\nDELTA_SCF_SPIN ALPHA')
r=table(w)[0]
assert r['status'] in ('CONVERGED','CONTAMINATED') and r['converged']=='1' and r['named_quantity']=='affinity(-dE)'
assert abs(float(r['named_energy'])+float(r['delta_e']))<1e-12
assert abs(final_energy(w)-float(r['e_initial']))<1e-8
print('DELTA_SCF ADD: affinity = -dE, initial state restored: PASS',flush=True)

# With MP2 the (HF+MP2) differences go to their own table, marked PARTIAL (HF stability not available).
w,out=run('mp2','DELTA_SCF ON\nDELTA_SCF_PROCESS REMOVE\nDELTA_SCF_SPIN ALPHA',replace=BASE.replace('SCF Hartree-Fock','SCF Hartree-Fock\nREFERENCE U\nMP2 ON\nMP2_CORE ALL_ELECTRONS\nMP2_RUN_AS_DIAGNOSTIC ON'))
m=table(w,'res_delta_scf_mp2.csv')[0]
assert m['status']=='PARTIAL' and abs(float(m['delta_e'])-(float(m['e_mp2_final'])-float(m['e_mp2_initial'])))<1e-12
print('DELTA_SCF + MP2 table marked PARTIAL: PASS',flush=True)

# Without a quantum proton species there is nothing to do, and nothing is written.
w,out=run('noproton','DELTA_SCF ON',replace=BASE.replace('BASIS PROTON MINIMAL-MC-MP2\n','').replace('GAS PROTON ALPHA 1\n','').replace('GAS PROTON BETA 1\n',''))
assert 'DELTA_SCF: DELTA_SCF needs exactly one quantum proton species.' in out,out[-1500:]
assert not (w/'res_delta_scf.csv').exists()
print('DELTA_SCF without a quantum proton: refused: PASS',flush=True)

# REFERENCE R cannot hold an unequal proton count: both rows say so and publish no energy
# (a failed ALPHA used to be copied to BETA as "equivalent" with a fabricated energy).
w,out=run('refr','DELTA_SCF ON\nDELTA_SCF_PROCESS REMOVE',replace=BASE.replace('SCF Hartree-Fock','SCF Hartree-Fock\nREFERENCE R'))
rr={r['spin']:r for r in table(w)}
for sp_ in ('ALPHA','BETA'):
    assert rr[sp_]['status']=='NOT_PREPARED' and rr[sp_]['e_final']=='' and rr[sp_]['delta_e']=='' and rr[sp_]['converged']=='0',rr[sp_]
print('DELTA_SCF failed sector publishes no energy, also in the spin-inversion copy: PASS',flush=True)

# invalid values are rejected at Load
for bad in ('DELTA_SCF MAYBE','DELTA_SCF_PROCESS SWAP','DELTA_SCF_SPIN GAMMA'):
    w,out=run('bad_'+bad.replace(' ','_'),bad)
    assert 'AGAVE INPUT ERROR' in out,bad
print('DELTA_SCF keys out of range rejected: PASS',flush=True)
