#!/usr/bin/env python3
"""R0 golden: every JobManager keyword alias must yield the same parsed SCF state
as its canonical spelling (oracle: the CALCULATION SETTINGS table of result.out)."""
import os,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
EXE=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch/agave_batch').resolve()
WORK=Path(tempfile.mkdtemp(prefix='agave-aliases-'))
ENV=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',AGAVE_NUCLEAR_BASIS=str(ROOT/'data/NUCLEAR_BASIS/PB45_AGAVE'))
# (spellings, value, row label in CALCULATION SETTINGS); first spelling is canonical.
GROUPS=[
 (['MAX_CYCLES','MAXCYCLES'],'37','Maximum cycles'),
 (['DENSITY_TOLERANCE','DENSITYTOLERANCE'],'3e-7','Density-change guard'),
 (['RESIDUAL_TOLERANCE','RESIDUALTOLERANCE'],'2e-7','Global residual tolerance'),
 (['FIT_TOLERANCE','FITTOLERANCE'],'3e-4','Fit tolerance'),
 (['MINMAX_TOLERANCE','M_TOLERANCE','MINMAXTOLERANCE'],'4e-5','MinMax M tolerance'),
 (['SCREENING_TOLERANCE','SCREENINGTOLERANCE'],'1e-9','Screening threshold'),
 (['AUX_METRIC_THRESHOLD','AUXILIARY_METRIC_THRESHOLD','AUXMETRICTOLERANCE','LINEAR_DEPENDENCE_TOLERANCE'],'1e-7','Aux metric relative cutoff'),
 (['PARALLEL_INTEGRALS','PARALLELINTEGRALS'],'OFF','Parallel integrals'),
]
def settings(name,lines):
    work=WORK/name;work.mkdir()
    shutil.copy(ROOT/'tests/mp2/multicomponent/data/BASIS',work/'BASIS')
    (work/'mol.xyz').write_text('1\nH\nH 0 0 0\n')
    (work/'job.inp').write_text('GEOMETRY XYZ mol.xyz\nBASIS ELECTRON MINIMAL-MC-MP2\nQUANTUM_HYDROGENS NONE\n'
        'GAS ELECTRON ALPHA 1\nGAS ELECTRON BETA 0\nSCF Hartree-Fock\nREFERENCE U\nMP2 OFF\nOUTPUT result\n'+lines+'\nEND\n')
    run=subprocess.run([str(EXE),'job.inp'],cwd=work,env=dict(ENV,AGAVE_BASIS=str(work/'BASIS')),text=True,capture_output=True,timeout=180)
    assert run.returncode==0,run.stderr[-2000:]
    out=(work/'result.out').read_text().splitlines()
    rows=[l for l in out[out.index('CALCULATION SETTINGS'):] if l.startswith('| ') and l.count('|')>=3]
    assert rows,'no settings table in '+name
    return {r.split('|')[1].strip():r.split('|')[2].strip() for r in rows}
default=settings('default','')
canonical=settings('canonical','\n'.join(f'{s[0]} {v}' for s,v,_ in GROUPS))
for _,v,label in GROUPS:   # the oracle must actually see every keyword
    assert canonical[label]!=default[label],f'{label} is not observable (default == set value)'
nmax=max(len(s) for s,_,_ in GROUPS)
for k in range(1,nmax):
    got=settings(f'alias{k}','\n'.join(f'{s[min(k,len(s)-1)]} {v}' for s,v,_ in GROUPS))
    for s,_,label in GROUPS:
        assert got[label]==canonical[label],f'alias {s[min(k,len(s)-1)]}: {label} {got[label]} != {canonical[label]}'
print(f'keyword aliases give the canonical parsed state ({sum(len(s)-1 for s,_,_ in GROUPS)} aliases): PASS')
