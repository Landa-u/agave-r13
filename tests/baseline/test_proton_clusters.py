#!/usr/bin/env python3
"""A2c: proton density clusters (global PROTON species on a single classical O). Tolerances come from observed runs."""
import csv,os,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
EXE=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch/agave_batch').resolve()
WORK=Path(tempfile.mkdtemp(prefix='agave-clusters-'))
ENV=dict(os.environ,OMP_NUM_THREADS='1')
DATA=ROOT/'tests/mp2/multicomponent/data'
def run(name,ea,eb,pa,pb,extra='ANGULAR_CLUSTERS ON',fractions='0.9,0.7,0.5,0.3',reference='U'):
    w=WORK/name;w.mkdir();shutil.copy(DATA/'BASIS',w/'BASIS');shutil.copy(DATA/'oxygen.xyz',w/'oxygen.xyz')
    (w/'job.inp').write_text(f'GEOMETRY XYZ oxygen.xyz\nBASIS ELECTRON MINIMAL-MC-MP2\nBASIS PROTON MINIMAL-MC-MP2\nSCF Hartree-Fock\nTOLERANCE 1e-8\nRESIDUAL_TOLERANCE 1e-5\nDENSITY_TOLERANCE 1e-4\nDIIS ON\nDAMPING ON\nMIXING 0.15\nMAX_CYCLES 120\nQUANTUM_HYDROGENS NONE\nGAS ELECTRON ALPHA {ea}\nGAS ELECTRON BETA {eb}\nGAS PROTON ALPHA {pa}\nGAS PROTON BETA {pb}\nREFERENCE {reference}\nMP2 OFF\nSTATIC_ANALYSIS ON\nSTATIC_ORIGIN 1\n{('ANGULAR_CLUSTER_FRACTIONS '+fractions+chr(10)) if fractions else ''}{extra}\nOUTPUT result\nEND\n')
    p=subprocess.run([str(EXE),'job.inp'],cwd=w,env=dict(ENV,AGAVE_BASIS=str(w/'BASIS')),text=True,capture_output=True,timeout=600)
    assert p.returncode==0,p.stderr
    rows={}
    for line in (w/'result_angular_clusters.csv').read_text().splitlines()[1:]:
        k,v,_=(line.split(',')+['',''])[:3];rows[k]=v
    return rows,p.stdout

# OH-: one proton, one cluster centred on the nucleus.
r,out=run('oh',5,5,1,0)
assert r['summary.status']=='STABLE' and r['summary.clusters_found'].startswith('1 of 1'),r
assert float(r['isovalue_90pct.cluster1.distance'])<1e-6
print('OH-: one cluster on the nucleus, STABLE: PASS',flush=True)

# H2O, both protons alpha: two lobes on opposite sides, 180 degrees, equal distances, certified distance agreement flagged honestly.
r,out=run('w2a',4,4,2,0)
assert r['summary.status']=='STABLE' and r['summary.clusters_found'].startswith('2 of 2'),r
d1,d2=float(r['isovalue_90pct.cluster1.distance']),float(r['isovalue_90pct.cluster2.distance'])
assert abs(d1-d2)<1e-6 and 0.45<d1<0.6,(d1,d2)
assert abs(float(r['main.angle_1_2'].split()[0])-180)<1e-3 and r['main.angle_1_2.basin_charges_near_one']=='yes'
print('H2O 2 alpha protons: two lobes, 180 deg, STABLE: PASS',flush=True)

# default fractions (key absent) give a result
r,out=run('w2a_default',4,4,2,0,fractions=None)
assert r['summary.status']=='STABLE' and 'isovalue_10pct.clusters' in r,r
cert=(WORK/'w2a_default/result.certification.csv').read_text().splitlines()
bad=[l for l in cert if 'PROTON_CLUSTERS' in l and 'GRID_NOT_CONVERGED' in l]
assert not bad,bad[:3]   # default mesh 0.05 and the per-key tolerances certify the two-lobe case
print('Default isovalue fractions, default mesh certified (distances, angle, basin charge): PASS',flush=True)

# H2O, one alpha and one beta proton share the same s-like density: one cluster, flagged as differing from N.
r,out=run('w11',4,4,1,1)
assert r['summary.status']=='COUNT_DIFFERS_FROM_N' and r['summary.clusters_found'].startswith('1 of 2'),r
print('H2O 1 alpha + 1 beta: one cluster, COUNT_DIFFERS_FROM_N: PASS',flush=True)

# restricted reference: both spin blocks share the density, one s-like cluster for 1 alpha + 1 beta proton
r,out=run('w11_r',4,4,1,1,reference='R')
assert r['summary.status']=='COUNT_DIFFERS_FROM_N' and r['summary.clusters_found'].startswith('1 of 2'),r
print('Restricted reference (R): PASS',flush=True)

# invalid keys are rejected at Load
for bad in ('ANGULAR_CLUSTER_MESH 0.03','ANGULAR_CLUSTER_FRACTIONS 1.5','ANGULAR_CLUSTER_FRACTIONS 0.5,x','ANGULAR_CLUSTER_FRACTIONS 0.5,0.5','ANGULAR_CLUSTER_FRACTIONS 1e-4','ANGULAR_CLUSTER_TOL 0','ANGULAR_GRID_TOL -1','ANGULAR_CLUSTERS MAYBE'):
    w=WORK/('bad_'+bad.replace(' ','_').replace(',','_'));w.mkdir();shutil.copy(DATA/'BASIS',w/'BASIS');(w/'mol.xyz').write_text('1\nH\nH 0 0 0\n')
    (w/'job.inp').write_text('GEOMETRY XYZ mol.xyz\nBASIS ELECTRON MINIMAL-MC-MP2\nSCF Hartree-Fock\nOUTPUT r\n'+bad+'\nEND\n')
    p=subprocess.run([str(EXE),'job.inp'],cwd=w,env=dict(ENV,AGAVE_BASIS=str(w/'BASIS')),text=True,capture_output=True,timeout=60)
    assert 'AGAVE INPUT ERROR' in p.stdout+p.stderr,bad
print('Cluster keys out of range rejected: PASS',flush=True)
print('Artifacts:',WORK)
