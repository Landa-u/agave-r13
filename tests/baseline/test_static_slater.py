#!/usr/bin/env python3
"""Static descriptors independent of MP2 and HYDROGEN Slater limits."""
import csv,os,shutil,subprocess,sys,tempfile
import math
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
EXE=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch/agave_batch').resolve()
WORK=Path(tempfile.mkdtemp(prefix='agave-static-slater-'))
ENV=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',AGAVE_NUCLEAR_BASIS=str(ROOT/'data/NUCLEAR_BASIS/PB45_AGAVE'))
def calculate(name,geometry,extra,timeout=180,scf='DIIS ON\nDAMPING ON\nMIXING 0.15\nMAX_CYCLES 120'):
    work=WORK/name;work.mkdir()
    shutil.copy(ROOT/'tests/mp2/multicomponent/data/BASIS',work/'BASIS')
    (work/'mol.xyz').write_text(geometry)
    (work/'job.inp').write_text('GEOMETRY XYZ mol.xyz\nBASIS ELECTRON MINIMAL-MC-MP2\nSCF Hartree-Fock\nTOLERANCE 1e-8\nRESIDUAL_TOLERANCE 1e-5\nDENSITY_TOLERANCE 1e-4\n'+scf+'\nOUTPUT result\n'+extra+'\nEND\n')
    run=subprocess.run([str(EXE),'job.inp'],cwd=work,env=dict(ENV,AGAVE_BASIS=str(work/'BASIS')),text=True,capture_output=True,timeout=timeout)
    (work/'console.log').write_text(run.stdout+run.stderr)
    assert run.returncode==0,run.stderr
    return work,run.stdout+run.stderr

work,log=calculate('spherical_h','1\nH\nH 0 0 0\n','QUANTUM_HYDROGENS NONE\nGAS ELECTRON ALPHA 1\nGAS ELECTRON BETA 0\nREFERENCE U\nMP2 OFF\nSTATIC_ANALYSIS ON\nSTATIC_ORIGIN 1')
assert 'STATIC ANALYSIS:' in log and 'observables retained' in log,log[-3000:]
assert len(list(work.glob('*.csv')))==4   # certification, energy, timers and the radial profile
records=list(csv.DictReader((work/'result.certification.csv').read_text().splitlines()[1:]))
values={r['detail'].split('term=')[1].split(';')[0]:float(r['value']) for r in records if r['criterion']=='static_analysis.value'}
prefix='ELECTRON_0.'
assert abs(values[prefix+'N']-1)<1e-5
assert abs(values[prefix+'sum_l_i_squared'])<1e-10
assert abs(values[prefix+'L_total_squared'])<1e-10
assert abs(values[prefix+'T_angular'])<1e-10
assert abs(values[prefix+'T_Pauli'])<1e-5
assert values[prefix+'partition_residual']<1e-5
assert values[prefix+'contact_alpha_beta']==0
print('Spherical one-particle limit, normalization, angular energy, Pauli, partition: PASS',flush=True)
# Radial profile: spherical average of the density about the origin on the radial mesh of the main grid.
rad=list(csv.DictReader((work/'result_angular_radial.csv').read_text().splitlines()))
r=[float(x['r_bohr']) for x in rad];rho=[float(x['rho_bohr-3']) for x in rad];dist=[float(x['radial_distribution_bohr-1']) for x in rad]
assert len(rad)>50 and {x['species'] for x in rad}=={'ELECTRON_0'} and r==sorted(r)
assert all(abs(d-4*math.pi*a*a*q)<=1e-9*max(1,abs(d)) for a,q,d in zip(r,rho,dist))
assert all(abs(float(x['rho_alpha_bohr-3'])-q)<=1e-9*q+1e-300 and float(x['rho_beta_bohr-3'])==0 for x,q in zip(rad,rho))   # one alpha electron
assert rho[0]==max(rho) and all(a>=b-1e-12 for a,b in zip(rho,rho[1:]))                       # a 1s density only decays
assert abs(sum(0.5*(dist[i]+dist[i+1])*(r[i+1]-r[i]) for i in range(len(r)-1))-1)<5e-3    # trapezoid of 4 pi r^2 rho: one electron
status={r_['detail'].split('term=')[1].split(';')[0]:r_['status'] for r_ in records if r_['criterion']=='static_analysis.value'}
assert values[prefix+'radial_norm_residual']<1e-5 and status[prefix+'radial_norm_residual']=='GRID_CHECK_PASSED'
assert values[prefix+'r_rho_max']<1e-5 and 0.9<values[prefix+'r_radial_max']<1.1              # density peaks at the nucleus, 4 pi r^2 rho near 1 bohr
assert abs(values[prefix+'r_radial_max']-r[dist.index(max(dist))])<0.11 and status[prefix+'r_radial_max']=='GRID_CHECK_PASSED'
print('Radial profile, H atom: table, norm, alpha/beta columns, maxima: PASS',flush=True)
# A1: Ylm weights. A 1s density is purely l=0, and Parseval holds: sum_l w_l = int rho^2.
assert abs(values[prefix+'Ylm_weight_l0']-values[prefix+'rho2_total'])<1e-6
assert all(abs(values[prefix+f'Ylm_weight_l{l}'])<1e-8 for l in range(1,5))
assert abs(values[prefix+'Ylm_weight_beyond_lmax'])<1e-6
print('Ylm weights, 1s: only l=0 and Parseval: PASS',flush=True)
# Angular supports one classical nucleus: an O atom with 2p^4 (px,py doubly occupied) has l=2 density content (even l by inversion).
work,log=calculate('ylm_lmax_o','1\nO\nO 0 0 0\n','QUANTUM_HYDROGENS NONE\nGAS ELECTRON ALPHA 4\nGAS ELECTRON BETA 4\nMP2 OFF\nSTATIC_ANALYSIS ON\nSTATIC_ORIGIN 1\nANGULAR_LMAX 2')
records=list(csv.DictReader((work/'result.certification.csv').read_text().splitlines()[1:]))
v={r['detail'].split('term=')[1].split(';')[0]:float(r['value']) for r in records if r['criterion']=='static_analysis.value'}
assert v[prefix+'Ylm_weight_l2']>1e-6 and prefix+'Ylm_weight_l3' not in v   # l>lmax is not reported
assert v[prefix+'Ylm_weight_beyond_lmax']>-1e-5
ylm=[r for r in records if r['criterion']=='static_analysis.value' and 'Ylm_weight' in r['detail']]
assert ylm and all(r['status']=='GRID_CHECK_PASSED' for r in ylm)
# 8 electrons, 4 alpha and 4 beta: the radial norm is checked against Tr(PS), and the profile is a table, not a list of criteria
norm=[r for r in records if r['criterion']=='static_analysis.value' and 'radial_norm_residual' in r['detail']]
assert len(norm)==1 and float(norm[0]['value'])<1e-5 and norm[0]['status']=='GRID_CHECK_PASSED',norm
assert 'angular_radial' not in (work/'result.certification.csv').read_text()
rad=list(csv.DictReader((work/'result_angular_radial.csv').read_text().splitlines()))
assert rad and all(abs(float(x['rho_alpha_bohr-3'])+float(x['rho_beta_bohr-3'])-float(x['rho_bohr-3']))<=1e-9*float(x['rho_bohr-3'])+1e-300 for x in rad)   # alpha + beta = total
assert all(abs(float(x['rho_alpha_bohr-3'])-float(x['rho_beta_bohr-3']))<=1e-6*float(x['rho_bohr-3'])+1e-300 for x in rad)   # closed shell
assert 0.05<v[prefix+'r_radial_max']<3
print('Ylm weights, O atom with ANGULAR_LMAX 2: PASS',flush=True)
# a system with two classical nuclei is rejected up front
work=WORK/'two_classical';work.mkdir()
shutil.copy(ROOT/'tests/mp2/multicomponent/data/BASIS',work/'BASIS');(work/'mol.xyz').write_text('2\nH2\nH 0 0 0\nH 0 0 0.74\n')
(work/'job.inp').write_text('GEOMETRY XYZ mol.xyz\nBASIS ELECTRON MINIMAL-MC-MP2\nSCF Hartree-Fock\nQUANTUM_HYDROGENS NONE\nGAS ELECTRON ALPHA 1\nGAS ELECTRON BETA 1\nMP2 OFF\nSTATIC_ANALYSIS ON\nOUTPUT r\nEND\n')
run=subprocess.run([str(EXE),'job.inp'],cwd=work,env=dict(ENV,AGAVE_BASIS=str(work/'BASIS')),text=True,capture_output=True,timeout=120)
assert 'exactly one classical nucleus' in run.stdout+run.stderr,(run.stdout+run.stderr)[-2000:]
print('Angular rejects two classical nuclei: PASS',flush=True)
# O2- has a degenerate 2p triplet: one row, pure l=1 (rotation-invariant), and the partners get no rows of their own.
work,log=calculate('orb_o2m','1\nO\nO 0 0 0\n','QUANTUM_HYDROGENS NONE\nGAS ELECTRON ALPHA 5\nGAS ELECTRON BETA 5\nMP2 OFF\nSTATIC_ANALYSIS ON\nSTATIC_ORIGIN 1\nANGULAR_LMAX 4')
records=list(csv.DictReader((work/'result.certification.csv').read_text().splitlines()[1:]))
orb={r['detail'].split('term=')[1].split(';')[0]:float(r['value']) for r in records if r['criterion']=='static_analysis.value' and 'orbital_' in r['detail']}
assert abs(orb[prefix+'orbital_1_Ylm_weight_l0']-1)<1e-8 and abs(orb[prefix+'orbital_3_Ylm_weight_l1']-1)<1e-8
assert not any('orbital_4' in k or 'orbital_5' in k for k in orb)
print('Degenerate 2p subspace in one row, pure l=1: PASS',flush=True)
# out-of-range keys are rejected at Load
for bad in ('ANGULAR_LMAX 5','ANGULAR_LMAX -1','ANGULAR_DEGENERACY_TOL -1','ANGULAR_DEGENERACY_TOL 2'):
    work=WORK/('bad_'+bad.replace(' ','_'));work.mkdir()
    shutil.copy(ROOT/'tests/mp2/multicomponent/data/BASIS',work/'BASIS');(work/'mol.xyz').write_text('1\nH\nH 0 0 0\n')
    (work/'job.inp').write_text('GEOMETRY XYZ mol.xyz\nBASIS ELECTRON MINIMAL-MC-MP2\nSCF Hartree-Fock\nOUTPUT r\n'+bad+'\nEND\n')
    run=subprocess.run([str(EXE),'job.inp'],cwd=work,env=dict(ENV,AGAVE_BASIS=str(work/'BASIS')),text=True,capture_output=True,timeout=60)
    assert 'AGAVE INPUT ERROR' in run.stdout+run.stderr,bad
print('ANGULAR_LMAX / ANGULAR_DEGENERACY_TOL out of range rejected: PASS',flush=True)

for name,count,na,nb,reference in [('single',1,1,0,'U'),('opposite_r',2,1,1,'R'),('opposite_u',2,1,1,'U')]:
    geometry=(ROOT/'tests/mp2/multicomponent/data/water.xyz').read_text()
    selectors='H1' if count==1 else 'ALL'
    work,log=calculate(name,geometry,f'BASIS HYDROGEN PB4-D\nQUANTUM_HYDROGENS {selectors}\nHYDROGEN_WAVEFUNCTION SLATER_LOCAL\nGAS ELECTRON ALPHA 5\nGAS ELECTRON BETA 5\nGAS HYDROGEN ALPHA {na}\nGAS HYDROGEN BETA {nb}\nREFERENCE {reference}\nMP2 ON\nMP2_CONTACT NONE',600)
    report=(work/'result_mp2_report.txt').read_text()
    assert 'NOT_IMPLEMENTED' not in report and 'HYDROGEN_SLATER_FERMIONIC' in report,report[-3000:]
    assert 'NUMERIC_FAILURE' not in report,report[-3000:]
    import re
    pp=re.search(r'^  pp .*?energy=([-+\deE.]+) count=(\d+)',report,re.M)
    assert pp,report[-3000:]
    if count==1:assert abs(float(pp.group(1)))<1e-12 and int(pp.group(2))==0
    else:assert abs(float(pp.group(1)))>1e-8 and int(pp.group(2))>0
    print('Slater HYDROGEN '+name+': PASS (numerical sector; no orbital-stability certification)',flush=True)
oxygen=(ROOT/'tests/mp2/multicomponent/data/oxygen.xyz').read_text()
work,log=calculate('parallel_proton',oxygen,'QUANTUM_HYDROGENS NONE\nBASIS PROTON MINIMAL-MC-MP2\nGAS ELECTRON ALPHA 4\nGAS ELECTRON BETA 4\nGAS PROTON ALPHA 2\nGAS PROTON BETA 0\nREFERENCE U\nMP2 ON\nMP2_CONTACT NONE',180)
report=(work/'result_mp2_report.txt').read_text()
import re
pp=re.search(r'^  pp model=PROTON_FERMIONIC energy=([-+\deE.]+) count=(\d+)',report,re.M)
assert pp and math.isfinite(float(pp.group(1))) and int(pp.group(2))>0,report[-3000:]
print('Shared fermionic same-spin pp channel (global proton reference; symmetry-suppressed energy): PASS',flush=True)
print('HYDROGEN–Slater parallel-spin water reference: SCF does not converge; not counted as a passed full-system case',flush=True)
print('Artifacts:',WORK)

