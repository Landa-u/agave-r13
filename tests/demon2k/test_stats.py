#!/usr/bin/env python3
"""Gate demon2k-7: statistics, g(r) and Lindemann (src/MDAnalysis.h) against the deMon2k runs h2o_nve and h2o_nvt.
data/*.rec are the records of their deMon.trj: step, T, K, Epot, Esys, Etot and the coordinates in bohr.
Usage: test_stats.py [build dir with the batch objects]"""
import csv,math,os,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
BUILD=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch').resolve()
DATA=ROOT/'tests/demon2k/data'
WORK=Path(tempfile.mkdtemp(prefix='agave-stats-'))
objs=[str(o) for o in sorted(BUILD.glob('*.o')) if o.name!='main.o']
cmd=['g++','-std=gnu++11','-O2','-fopenmp','-DBATCH','-DAGAVE_OPENMP','-I',str(ROOT/'src'),str(ROOT/'tests/demon2k/md_run.cpp')]+objs+['-llapacke','-llapack','-lblas','-o',str(WORK/'md_run')]
for attempt in range(3):   # this machine's g++ crashes at random
    p=subprocess.run(cmd,text=True,capture_output=True)
    if p.returncode==0: break
assert p.returncode==0,p.stderr[-2000:]
BOHR=1/1.8897261349309467   # src/Units.cpp
count=[0]
def stats(records,*options,expect_ok=True):
    count[0]+=1; w=WORK/f's{count[0]}'; w.mkdir()
    p=subprocess.run([str(WORK/'md_run'),'stats',str(records),*options],cwd=w,text=True,capture_output=True)
    assert (p.returncode==0)==expect_ok,(options,p.stdout,p.stderr)
    if not expect_ok: return p.stdout,None,None
    table={r['quantity']:r for r in csv.DictReader((w/'md_statistics.csv').read_text().splitlines())}
    rdf=[{k:float(v) for k,v in r.items()} for r in csv.DictReader((w/'md_rdf.csv').read_text().splitlines())] if (w/'md_rdf.csv').exists() else None
    return p.stdout,table,rdf
def close(row,column,value,tol): return abs(float(row[column])-value)<tol

# h2o_nve: the final tables of deMon.out (section 7, block D of the sheet)
_,t,_=stats(DATA/'h2o_nve.rec')
assert t['temperature_K']['steps']=='50' and close(t['temperature_K'],'mean',622.659,1e-3) and close(t['temperature_K'],'deviation',270.373,1e-3),t['temperature_K']
assert close(t['total_Eh'],'mean',-74.732793106,1e-9),t['total_Eh']
# exact (rational arithmetic) deviation 1.0141806e-4. deMon2k prints 1.01417e-4; the sheet's "direct" 1.01408e-4 came from
# <x^2> - <x>^2 in double precision and is the one off by cancellation
assert close(t['total_Eh'],'deviation',1.0141806e-4,2e-11),t['total_Eh']
for q,lo,hi in (('kinetic_Eh',0.002448911,0.015278499),('potential_Eh',-74.748232801,-74.735120033),('total_Eh',-74.732954302,-74.732626424)):
    assert close(t[q],'minimum',lo,1e-9) and close(t[q],'maximum',hi,1e-9),t[q]
assert close(t['lindemann'],'mean',0.0577,5e-5),t['lindemann']
print(f"h2o_nve: <T> = {float(t['temperature_K']['mean']):.3f} K, deviation {float(t['temperature_K']['deviation']):.3f} K, <Etot> = {float(t['total_Eh']['mean']):.9f}, "
      f"deviation {float(t['total_Eh']['deviation']):.5e} (exact 1.0141806e-4; deMon2k prints 1.01417e-4; by sums of squares 1.01408e-4), extrema as deMon.out, Lindemann {float(t['lindemann']['mean']):.4f}: PASS",flush=True)

# h2o_nvt, with the conserved quantity of the chain (Esys, line 5 of each record)
_,t,_=stats(DATA/'h2o_nvt.rec')
assert t['temperature_K']['steps']=='200' and close(t['temperature_K'],'mean',290.730,1e-3) and close(t['temperature_K'],'deviation',165.275,1e-3),t['temperature_K']
assert close(t['kinetic_Eh'],'mean',0.004143096,1e-9) and close(t['kinetic_Eh'],'deviation',0.002355273,1e-9),t['kinetic_Eh']
assert close(t['total_Eh'],'deviation',0.002510823,1e-9),t['total_Eh']
assert close(t['conserved_Eh'],'mean',-74.732880641,1e-9) and close(t['conserved_Eh'],'deviation',5.01e-5,1e-7),t['conserved_Eh']
for q,lo,hi in (('kinetic_Eh',0.000313397,0.011365258),('potential_Eh',-74.748368494,-74.738467023),('total_Eh',-74.745205104,-74.732701580)):
    assert close(t[q],'minimum',lo,1e-9) and close(t[q],'maximum',hi,1e-9),t[q]
assert close(t['lindemann'],'mean',0.0391,5e-5),t['lindemann']
print(f"h2o_nvt: <T> = {float(t['temperature_K']['mean']):.3f} K, deviation {float(t['temperature_K']['deviation']):.3f} K, <K>, deviations of K and Etot and extrema as deMon.out, "
      f"<Esys> = {float(t['conserved_Eh']['mean']):.9f}, Lindemann {float(t['lindemann']['mean']):.4f}: PASS",flush=True)

# Equilibration left out: steps 101 to 200
_,t,_=stats(DATA/'h2o_nvt.rec','first=101')
assert t['temperature_K']['steps']=='100' and close(t['temperature_K'],'mean',290.6,0.05),t['temperature_K']
print(f"h2o_nvt from step 101: 100 steps, <T> = {float(t['temperature_K']['mean']):.1f} K (sheet: 290.6): PASS",flush=True)

# Mean distance and g(r) against a direct evaluation here
frames=[list(map(float,l.split()))[6:] for l in (DATA/'h2o_nvt.rec').read_text().splitlines()[1:]]
d=lambda x,i,j:math.dist(x[3*i:3*i+3],x[3*j:3*j+3])*BOHR
dbar=[(d(x,0,1)+d(x,0,2)+d(x,1,2))/3 for x in frames]
out,t,g=stats(DATA/'h2o_nvt.rec','rdf=O-H','rmax=3','width=0.01')
assert close(t['mean_distance_A'],'mean',sum(dbar)/200,1e-9),t['mean_distance_A']   # all three pairs: deMon2k prints half of this
oh=[d(x,0,k) for x in frames for k in (1,2)]
hist=[0]*300
for r in oh: hist[int(r/0.01)]+=1
assert len(g)==300 and [int(b['count']) for b in g]==hist and 'RDF_OUTSIDE 0' in out,out
shell=lambda b:((b['r_A']+0.005)**3-(b['r_A']-0.005)**3)/27
assert abs(sum(b['g_sphere']*shell(b) for b in g)-1)<1e-12 and abs(sum(b['fraction_per_A'] for b in g)*0.01-1)<1e-12
peak=max(g,key=lambda b:b['count'])
print(f"h2o_nvt g(r) of O-H: 300 bins equal to a direct count, sum of g times the shell volume = volume of the sphere, peak at {peak['r_A']:.3f} A; <mean distance> = {float(t['mean_distance_A']['mean']):.6f} A: PASS",flush=True)

# A sphere smaller than the molecule and a width that does not divide it: nothing outside the array, the pairs beyond rmax are counted apart
out,t,g=stats(DATA/'h2o_nvt.rec','rdf=O-H','rmax=1.0','width=0.03')
outside=int(out.split('RDF_OUTSIDE')[1])
assert len(g)==34 and outside==sum(r>=1.0 for r in oh)>0 and sum(int(b['count']) for b in g)+outside==400,(len(g),outside)
assert abs(g[-1]['r_A']-0.995)<1e-12,g[-1]
_,_,hh=stats(DATA/'h2o_nvt.rec','rdf=H-H','rmax=3')
assert sum(int(b['count']) for b in hh)==200   # each pair once
for bad in (('rdf=O-Xe',),('rdf=O-H','width=0'),('rdf=O-H','rmax=-1'),('rdf=OH',),('rdf=O-H','rmax=1','width=1e10')):
    out,_,_=stats(DATA/'h2o_nvt.rec',*bad,expect_ok=False)
    assert 'FAILURE rdf' in out,out
print(f'g(r) with rmax = 1.0 A: {outside} of 400 O-H distances beyond rmax counted apart, last shell cut at rmax; H-H once per step; missing element, zero width or negative rmax refused: PASS',flush=True)

out,_,_=stats(WORK/'missing.rec',expect_ok=False)
assert 'FAILURE records' in out,out

# Five atoms at random (C H H O H), 30 steps: every pair lands in its own slot of the triangular array
import random
random.seed(5); el=['C','H','H','O','H']
fr=[[random.uniform(-3,3) for _ in range(15)] for _ in range(30)]
(WORK/'five.rec').write_text(' '.join(el)+'\n'+''.join(f'{n} 300 0.001 -75 -75 -75 '+' '.join(repr(v) for v in x)+'\n' for n,x in enumerate(fr,1)))
allp=[(i,j) for i in range(5) for j in range(i+1,5)]
pstd=lambda v:math.sqrt(sum((q-sum(v)/len(v))**2 for q in v)/len(v))
lind=sum(pstd([d(x,i,j) for x in fr])/(sum(d(x,i,j) for x in fr)/30) for i,j in allp)/10
for a,b in (('H','H'),('O','H'),('C','O'),('C','H')):
    _,t,g=stats(WORK/'five.rec',f'rdf={a}-{b}','rmax=12','width=0.05')
    hist=[0]*240
    for x in fr:
        for i,j in allp:
            if {el[i],el[j]}=={a,b}: hist[int(d(x,i,j)/0.05)]+=1
    assert [int(q['count']) for q in g]==hist,(a,b)
assert close(t['lindemann'],'mean',lind,1e-12) and close(t['mean_distance_A'],'mean',sum(sum(d(x,i,j) for i,j in allp)/10 for x in fr)/30,1e-12),t
print(f'Five atoms at random: g(r) of H-H, O-H, C-O and C-H, Lindemann ({lind:.4f}) and mean distance equal to a direct evaluation: PASS',flush=True)

# A rigid molecule at an energy of -75 with noise of 1e-9: no NaN, deviations not lost
rigid=WORK/'rigid.rec'
rigid.write_text('O H H\n'+''.join(f'{n} 300 0.001 -75 {-75+1e-9*(-1)**n!r} -75 0 0 0 0 1.4 -0.9 0 -1.4 -0.9\n' for n in range(1,1001)))
_,t,_=stats(rigid)
assert float(t['lindemann']['mean'])==0.0 and float(t['total_Eh']['deviation'])==0.0 and abs(float(t['conserved_Eh']['deviation'])/1e-9-1)<1e-5,t
print(f"Rigid molecule, 1000 steps: Lindemann = 0, deviation of a series -75 +- 1e-9 = {float(t['conserved_Eh']['deviation']):.6e}: PASS",flush=True)

# On a run: H2 NVE, 60 steps, statistics from step 21 equal to those of md_steps.csv
w=WORK/'h2';w.mkdir();shutil.copy(ROOT/'tests/mp2/integration/data/BASIS',w/'BASIS');(w/'mol.xyz').write_text('2\nH2\nH 0 0 0\nH 0 0 0.9\n')
(w/'job.inp').write_text('GEOMETRY XYZ mol.xyz\nQUANTUM_HYDROGENS NONE\nBASIS ELECTRON REGRESSION-S\nGAS ELECTRON ALPHA 1\nGAS ELECTRON BETA 1\nSCF Hartree-Fock\nTOLERANCE 1e-11\nRESIDUAL_TOLERANCE 1e-9\nDENSITY_TOLERANCE 1e-9\nMAX_CYCLES 200\nOUTPUT result\nEND\n')
p=subprocess.run([str(WORK/'md_run'),'job.inp','60','0.1','300','7','first=21','rdf=H-H','rmax=2','width=0.02'],cwd=w,env=dict(os.environ,OMP_NUM_THREADS='1',AGAVE_BASIS=str(w/'BASIS')),text=True,capture_output=True,timeout=3600)
assert p.returncode==0,(p.stdout[-1500:],p.stderr[-1500:])
rows=[{k:float(v) for k,v in r.items()} for r in csv.DictReader((w/'md_steps.csv').read_text().splitlines())][21:]
t={r['quantity']:r for r in csv.DictReader((w/'md_statistics.csv').read_text().splitlines())}
g=list(csv.DictReader((w/'md_rdf.csv').read_text().splitlines()))
for q in ('temperature_K','kinetic_Eh','potential_Eh','total_Eh'):
    x=[r[q] for r in rows]; m=sum(x)/len(x)
    assert t[q]['steps']=='40' and close(t[q],'mean',m,1e-12*max(1,abs(m))) and close(t[q],'minimum',min(x),1e-14) and close(t[q],'maximum',max(x),1e-14),(q,t[q])
x=[r['temperature_K'] for r in rows]; m=sum(x)/40
assert close(t['temperature_K'],'deviation',math.sqrt(sum((v-m)**2 for v in x)/40),1e-9),t['temperature_K']
assert sum(int(b['count']) for b in g)==40 and float(t['lindemann']['mean'])>0
shutil.rmtree(WORK)
print(f"H2 NVE on the run, steps 21 to 60: statistics equal to those of md_steps.csv, <T> = {m:.1f} K, Lindemann {float(t['lindemann']['mean']):.4f}, 40 distances in g(r): PASS",flush=True)
