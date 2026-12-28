#!/usr/bin/env python3
"""MP2 gate: mp2_audit stores the sector-sum / counting numbers; spin channels add up to the sector."""
import csv,os,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
EXE=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch/agave_batch').resolve()
w=Path(tempfile.mkdtemp(prefix='agave-mp2-audit-'))
shutil.copy(ROOT/'tests/mp2/integration/data/BASIS',w/'BASIS')
(w/'mol.xyz').write_text('2\nH2\nH 0 0 0\nH 0 0 0.74\n')
(w/'job.inp').write_text('GEOMETRY XYZ mol.xyz\nQUANTUM_HYDROGENS NONE\nBASIS ELECTRON REGRESSION-S\nGAS ELECTRON ALPHA 1\nGAS ELECTRON BETA 1\nSCF Hartree-Fock\nREFERENCE R\nTOLERANCE 1e-10\nMP2 ON\nMP2_CONTACT NONE\nOUTPUT result\nEND\n')
p=subprocess.run([str(EXE),'job.inp'],cwd=w,env=dict(os.environ,OMP_NUM_THREADS='1',AGAVE_BASIS=str(w/'BASIS')),text=True,capture_output=True,timeout=900)
assert p.returncode==0,p.stderr
rows=list(csv.reader((w/'result.certification.csv').read_text().splitlines()[2:]))
val=lambda name:[r[6] for r in rows if len(r)>6 and r[5]==name]
tol=1e-10
assert val('mp2_audit.sector')==['ee'] and val('mp2_audit.pass')==['1'],val('mp2_audit.pass')
assert float(val('mp2_audit.sector_sum_error')[0])<=float(val('mp2_audit.sector_sum_tol')[0])
assert float(val('mp2_audit.counting_error')[0])<=float(val('mp2_audit.counting_tol')[0]) and val('mp2_audit.count_mismatch')==['0']
# the spin-channel table is data, not a criterion: it lives in the .agvchk, not in certification.csv
chk=(w/'result.agvchk').read_text(errors='replace')
assert all(c in chk for c in ('ALPHA_ALPHA','ALPHA_BETA','BETA_BETA'))
print('mp2_audit numbers and spin channels: PASS')
