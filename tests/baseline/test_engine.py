#!/usr/bin/env python3
"""Gate demon2k-1: energy + gradient contract (src/Engine.h). Analytic gradient against central differences
of the contract's own energy for HF, ADFT and a PROTON species; additive term; failure report.
Usage: test_engine.py [agave_batch; its directory holds the objects]"""
import os,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
BUILD=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch/agave_batch').resolve().parent
WORK=Path(tempfile.mkdtemp(prefix='agave-engine-'))
objs=[str(o) for o in sorted(BUILD.glob('*.o')) if o.name!='main.o']
cmd=['g++','-std=gnu++11','-O2','-fopenmp','-DBATCH','-DAGAVE_OPENMP','-I',str(ROOT/'src'),str(ROOT/'tests/baseline/engine_fd.cpp')]+objs+['-llapacke','-llapack','-lblas','-o',str(WORK/'engine_fd')]
for attempt in range(3):   # this machine's g++ crashes at random
    p=subprocess.run(cmd,text=True,capture_output=True)
    if p.returncode==0: break
assert p.returncode==0,p.stderr[-2000:]
SCF='TOLERANCE {tol}\nRESIDUAL_TOLERANCE 1e-9\nDENSITY_TOLERANCE 1e-9\nMAX_CYCLES {cycles}\nOUTPUT result\nEND\n'
def run(name,xyz,inp,basis,expect_ok=True,tol='1e-11',h='1e-3',cycles=200):
    w=WORK/name;w.mkdir();shutil.copy(ROOT/basis,w/'BASIS');(w/'mol.xyz').write_text(xyz);(w/'job.inp').write_text('GEOMETRY XYZ mol.xyz\n'+inp+SCF.format(tol=tol,cycles=cycles))
    p=subprocess.run([str(WORK/'engine_fd'),'job.inp',h],cwd=w,env=dict(os.environ,OMP_NUM_THREADS='1',AGAVE_BASIS=str(w/'BASIS')),text=True,capture_output=True,timeout=1800)
    out={};
    for l in p.stdout.splitlines():
        k=l.split()
        if k and k[0] in('ENERGY','COMPLETE','MAX_DEVIATION','NET_FORCE','RETURN_DEVIATION','ADDITIVE_DEVIATION','TERMS_MINUS_ENERGY','BAD_INPUT','FAILURE'): out[k[0]]=' '.join(k[1:])
    out['OMITTED']=[l.split()[1] for l in p.stdout.splitlines() if l.startswith('OMITTED')]
    out['GRAD']=[l.split()[1:] for l in p.stdout.splitlines() if l.startswith('GRAD')]
    assert (p.returncode==0)==expect_ok,(name,p.stdout[-1500:],p.stderr[-1500:])
    return out
def check(name,o,tol):
    assert float(o['MAX_DEVIATION'])<tol,(name,o)
    assert float(o['NET_FORCE'])<1e-7,(name,o)
    assert float(o['RETURN_DEVIATION'])<1e-8 and float(o['ADDITIVE_DEVIATION'])<1e-9 and abs(float(o['TERMS_MINUS_ENERGY']))<1e-10,(name,o)
    assert o['BAD_INPUT']=='wrong_number_of_coordinates',o
    assert max(abs(float(g[2])) for g in o['GRAD'])>1e-3,(name,'gradient is trivially zero')
    print(f"{name}: gradient equals central differences (max dev {o['MAX_DEVIATION']}), returns to the same point, additive term and breakdown exact: PASS",flush=True)
MP2B='tests/mp2/integration/data/BASIS';MCB='tests/mp2/multicomponent/data/BASIS'
WATER='3\nwater, distorted\nO 0.0 0.0 0.0\nH 0.05 0.757 0.586\nH 0.0 -0.80 0.55\n'
o=run('h2_hf','2\nH2\nH 0 0 0\nH 0 0 0.9\n','QUANTUM_HYDROGENS NONE\nBASIS ELECTRON REGRESSION-S\nGAS ELECTRON ALPHA 1\nGAS ELECTRON BETA 1\nSCF Hartree-Fock\n',MP2B)
check('H2 Hartree-Fock',o,2e-6); assert o['COMPLETE']=='1' and not o['OMITTED'],o
o=run('h2o_adft',WATER,'QUANTUM_HYDROGENS NONE\nBASIS ELECTRON MINIMAL-MC-MP2\nAUX_BASIS GENERATED\nGAS ELECTRON ALPHA 5\nGAS ELECTRON BETA 5\nSCF Dirac-VWN\n',MCB,tol='1e-8',h='4e-3')   # longer step: see the note below
# The converged ADFT energy scatters by about 6e-8 Eh (a rigid translation changes it that much), so the
# differences carry about 2e-5 Eh/bohr of noise; the analytic gradient itself sums to zero (NET_FORCE).
# cota 8e-5: 600ffb9 subio el umbral auxiliar a 1e-8 (medido 6.0e-5)
check('H2O ADFT Dirac-VWN',o,8e-5); assert o['COMPLETE']=='1' and not o['OMITTED'],o
# D44: with a PROTON basis the derivative of its centres is part of the gradient of their atoms
o=run('oh_proton','2\nOH with one quantum proton\nO 0 0 0\nH 0.1 0 0.96\n','QUANTUM_HYDROGENS NONE\nBASIS ELECTRON MINIMAL-MC-MP2\nBASIS PROTON MINIMAL-MC-MP2\nGAS ELECTRON ALPHA 5\nGAS ELECTRON BETA 5\nGAS PROTON ALPHA 1\nGAS PROTON BETA 0\nSCF Hartree-Fock\n',MCB)
check('OH + quantum PROTON, Hartree-Fock',o,2e-5)
# MP2 energy without its gradient: the contract says so instead of handing an incoherent pair as complete
o=run('h2_mp2','2\nH2\nH 0 0 0\nH 0 0 0.9\n','QUANTUM_HYDROGENS NONE\nBASIS ELECTRON REGRESSION-S\nGAS ELECTRON ALPHA 1\nGAS ELECTRON BETA 1\nSCF Hartree-Fock\nREFERENCE R\nMP2 ON\nMP2_CONTACT NONE\n',MP2B)
assert o['COMPLETE']=='0' and 'mp2_correlation_gradient' in o['OMITTED'],o
print('MP2: energy includes the correlation, gradient reported incomplete (mp2_correlation_gradient omitted): PASS',flush=True)
# SCF that cannot converge: a reported failure
o=run('water_fail',WATER,'QUANTUM_HYDROGENS NONE\nBASIS ELECTRON MINIMAL-MC-MP2\nGAS ELECTRON ALPHA 5\nGAS ELECTRON BETA 5\nSCF Hartree-Fock\n',MCB,expect_ok=False,cycles=2)
assert o.get('FAILURE','').startswith('scf_not_converged'),o
print('SCF not converged: failure reported to the consumer: PASS',flush=True)
