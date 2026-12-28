#!/usr/bin/env python3
"""Gate U3b-1: ParseState maps every status string the emitters write onto the five states of the single registry."""
import entorno   # config propia
import subprocess,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
CASES=[('CERTIFIED','CERTIFIED'),('PASS','CERTIFIED'),('CONVERGED','CERTIFIED'),('NOT_CERTIFIED','NOT CERTIFIED'),('NOT CERTIFIED','NOT CERTIFIED'),
 ('FAILED','NOT CERTIFIED'),('NOT_CONVERGED','NOT CERTIFIED'),('PARTIAL','PARTIAL'),('Warning','PARTIAL'),('NOT_IMPLEMENTED','NOT RUN'),
 ('NOT_AVAILABLE','NOT RUN'),('NOT_RUN','NOT RUN'),('INFO','INFO'),('','INFO'),('1.0e-5','INFO')]
w=Path(tempfile.mkdtemp(prefix='agave-tel-'))
(w/'t.cpp').write_text('#include <Criteria.h>\n#include <cstdio>\nint main(){'+''.join('puts(StateText(ParseState("%s")));'%a for a,_ in CASES)+'}')
subprocess.run(['g++','-I',str(ROOT/'src'),str(w/'t.cpp'),str(ROOT/'src/Criteria.cpp'),'-o',str(w/'t')],check=True)
got=subprocess.run([str(w/'t')],text=True,capture_output=True,check=True).stdout.split('\n')[:-1]
for (a,b),g in zip(CASES,got): assert b==g,(a,b,g)
print('ParseState: %d status strings map onto the five states: PASS'%len(CASES))

# Gate U3b-2: snapshots fed through the real WinOPT/WinAngular signals switch the tab and grade the rows (headless).
import os,sys
GUI=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-gui/agave').resolve()
if not GUI.exists(): print('SKIP: GUI binary not built:',GUI); sys.exit(0)
D=ROOT/'tests/mp2/multicomponent/data'
e=dict(os.environ,AGAVE_LANG='en',QT_QPA_PLATFORM='offscreen',AGAVE_SELFTEST_TELEMETRY='1',AGAVE_SELFTEST_OPEN=str(D/'proton_baseline.inp'),
       AGAVE_BASIS=str(D/'BASIS'),AGAVE_NUCLEAR_BASIS=str(ROOT/'data/NUCLEAR_BASIS/PB45_AGAVE'))
# Gate U3b-2b: two water frames (the second stretched until one O-H bond breaks) plus a frame cut short, which must be dropped
(w/'t_opt_trajectory.xyz').write_text('3\nopt_cycle=0 scan_point=0 energy_Eh=-76.02\nO 0 0 0\nH 0.76 0.59 0\nH -0.76 0.59 0\n'
 '3\nopt_cycle=1 scan_point=2 energy_Eh=-76.0312345678\nO 0 0 0\nH 0.76 0.59 0\nH -2.5 0.59 0\n3\nopt_cycle=2 scan_point=2 energy_Eh=-76.04\nO 0 0 0\n')
e['AGAVE_SELFTEST_TRAJECTORY']=str(w/'t_opt_trajectory.xyz')
if len(sys.argv)>2: e['AGAVE_SELFTEST_TRAJSHOT']=sys.argv[2]
# Gate U3b-3b: propagator tables as batch writes them; the pole of lowest energy is the second line of the file
(w/'g_propagator_poles.csv').write_text('route,pole,energy_hartree,residue,character,active_space\nR1,1,0.5,0.9,Doublet:root0,3\nR1,2,0.25,0.1,Doublet:root1,3\nR2,1,0.75,0.6,Triplet:root0,3\n')
(w/'g_propagator_certification.csv').write_text('route,status\nR1,Certified\nR2,Certified\n')
(w/'g_propagator_summary.txt').write_text('AGAVE PROPAGATOR SUMMARY\nCERTIFICATION: Warning\n')   # every route certified, the run is not: batch caps the routes with the run status
(w/'g_propagator_active_space.csv').write_text('n_active_p,max_pole_shift_eV,tol_eV,capture_error,status,step_shift_eV\n1,0.9,0.01,0,INFO,\n2,0.2,0.01,0,FAIL,0.7\n3,0,0.01,0,REFERENCE,0.2\n')
e['AGAVE_SELFTEST_G1PP']=str(w/'g')
if len(sys.argv)>3: e['AGAVE_SELFTEST_G1SHOT']=sys.argv[3]
r=subprocess.run([str(GUI)],cwd=D,env=e,text=True,capture_output=True,timeout=300)
assert r.returncode==0,r.stderr[-500:]
J={l.split()[1]:l for l in r.stderr.splitlines() if l.startswith('TRAJ ')}
assert J['last'].startswith('TRAJ last frames 2 at 1 bonds 1 | ') and 'point 2 · cycle 1 · E = -76.0312345678 Eh · 2/2' in J['last'],J
assert J['first'].startswith('TRAJ first frames 2 at 0 bonds 2 | ') and '· 1/2' in J['first'],J
assert J['reset'].startswith('TRAJ reset frames 0 at 0 bonds 0 | No trajectory yet'),J
print('OPT trajectory: frames read from the .xyz, newest shown, slider picks a frame, bonds by covalent radii, cut frame dropped, reset clears: PASS')
T={}
for l in r.stderr.splitlines():
    if l.startswith('TEL '): p=l.split(' | '); T[p[0].split()[1]]=(int(p[0].split()[3]),[x.split('=',1)[1] for x in p[1:]],dict(x.split('=',1) for x in p[1:]))
assert T['idle'][0]==0 and set(T['idle'][1])=={'NOT RUN'},T['idle']
s=T['scf'][2]
assert T['scf'][0]==0 and s['thermodynamic_change']=='CERTIFIED' and s['global_residual']=='PARTIAL' and s['block_residual']=='PARTIAL',s
assert s['orthonormality']=='CERTIFIED' and s['idempotency']=='PARTIAL' and s['symmetry']=='NOT RUN' and s['SCF_STREAK']=='PARTIAL',s
assert T['idle'][2]['spin_contamination']=='NOT RUN' and s['spin_contamination']=='PARTIAL',s   # Gate U3b-3a: contamination warns, never fails
o=T['opt'][2]
assert T['opt'][0]==2 and (o['max_force'],o['rms_force'],o['max_displacement'],o['rms_displacement'])==('CERTIFIED','PARTIAL','CERTIFIED','CERTIFIED'),o
o=T['opt-halted'][2]
assert T['opt-halted'][0]==2 and o['rms_force']=='NOT CERTIFIED' and o['max_force']=='CERTIFIED',o
assert T['angular-running'][0]==4,T['angular-running']
assert T['angular-done'][0]==4 and T['angular-done'][1].count('NOT CERTIFIED')==3,T['angular-done']
MK=('mp2_denominator_warning','mp2_amplitude_warning','mp2_denominator_zero','mp2_spin','mp2_sector_sum','mp2_stability')
m=T['mp2-running'][2];assert T['mp2-running'][0]==5 and all(m[k]=='NOT RUN' for k in MK),m
m=T['mp2-done'][2];assert T['mp2-done'][0]==5 and [m[k] for k in MK]==['CERTIFIED','PARTIAL','CERTIFIED','PARTIAL','NOT CERTIFIED','PARTIAL'],m
m=T['mp2-edge'][2];assert [m[k] for k in MK]==['CERTIFIED','NOT CERTIFIED','CERTIFIED','CERTIFIED','CERTIFIED','PARTIAL'],m   # on the thresholds: same verdict as batch
s=T['scf-early'][2];assert (s['thermodynamic_change'],s['adft_minmax'])==('PARTIAL','PARTIAL'),s   # cycle 2 is not judged; a negative gap is not met
o=T['opt-saddle'][2];assert (o['max_force'],o['rms_force'],o['max_displacement'],o['rms_displacement'])==('NOT CERTIFIED','NOT CERTIFIED','INFO','INFO'),o
print('SCF cycle 2 and a negative Min-Max gap are not certified; a saddle stop is red, not green: PASS')
g=T['g1pp'][2];assert T['g1pp'][0]==6 and g['propagator_route_status']=='PARTIAL' and g['propagator_active_space']=='NOT CERTIFIED',g
G=[l for l in r.stderr.splitlines() if l.startswith('G1 ')];assert G==['G1 poles 3 rows 3 lowest 6.802846 route R1 selected 1','G1 strongest 13.605692 selected 0','G1 gone poles 0 rows 0 selected -1'],G
g=T['g1pp-gone'];assert g[0]==0 and g[2]['propagator_route_status']=='NOT RUN' and g[2]['propagator_active_space']=='NOT RUN',g
print('G1PP tab: pole table sorted by energy, a row selects its bar, route status and active-space shift graded from the batch tables: PASS')
print('MP2 tab: opens when the run starts; denominators, amplitudes, spin, sector sum graded; unavailable HF stability is PARTIAL: PASS')
print('SCF rows: convergence, block residual, orthonormality/idempotency/symmetry (-1 = not evaluated) and streak graded: PASS')
print('Telemetry switches SCF→OPT→Angular by itself; OPT rows go PARTIAL while running and NOT CERTIFIED when halted; Angular grid error and term count graded: PASS')
