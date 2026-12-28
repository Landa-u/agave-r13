"""Ayudas comunes de las pruebas de positron: LiH + e+ en batch."""
import os,re,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
EXE=Path(sys.argv[1] if len(sys.argv)>1 else ROOT/'src/build-batch/agave_batch').resolve()
WORK=Path(tempfile.mkdtemp(prefix='agave-positron-'))
HA=27211.386
KS='AUX_BASIS GENERATED\nGRID 75x302\nSCF Dirac-VWN\nTOLERANCE 1e-9\nRESIDUAL_TOLERANCE 1e-7\n'
def run(tag,basis,body,npos,exe=None,ea=2,eb=2,ref='U',pos=None):
    w=WORK/tag;w.mkdir();shutil.copy(ROOT/'tests/baseline/data/positron_lih.basis',w/'BASIS')
    (w/'m.xyz').write_text('2\nlih\nLi 0 0 0\nH 0 0 1.606\n')
    (w/'job.inp').write_text(f'GEOMETRY XYZ m.xyz\nBASIS ELECTRON {basis}\nBASIS POSITRON {pos or basis}\nGAS ELECTRON ALPHA {ea}\n'
        f'GAS ELECTRON BETA {eb}\nGAS POSITRON ALPHA {npos}\nGAS POSITRON BETA 0\nREFERENCE {ref}\n{body}OUTPUT res\nEND\n')
    env=dict(os.environ,OMP_NUM_THREADS='2',AGAVE_BASIS=str(w/'BASIS'))
    r=subprocess.run([str(exe or EXE),'job.inp'],cwd=w,env=env,capture_output=True,text=True,timeout=800)
    if exe and 'RESTART' in r.stdout: return [float(x) for x in re.search(r'RESTART (.*)',r.stdout).group(1).split()]
    if exe: return [(l.split()[1:3],float(l.split()[3])) for l in r.stdout.splitlines() if l.startswith('KERNEL')]
    s=(w/'res_summary.txt').read_text()
    assert 'Certified final matrices: YES' in s,(tag,s[:900])
    t=(w/'res.agvchk').read_text().split();i=[k for k,x in enumerate(t) if x=='SPECIES' and t[k+1]=='1']
    return float(re.search(r'Final energy: (\S+)',s).group(1)),(float(t[t.index('MOE',i[0])+1]) if i else None)
def build(name):
    objs=[str(o) for o in sorted(EXE.parent.glob('*.o')) if o.name!='main.o']
    subprocess.run(['g++','-std=gnu++11','-O2','-fopenmp','-DBATCH','-DAGAVE_OPENMP','-I',str(ROOT/'src'),str(ROOT/f'tests/baseline/{name}.cpp')]
        +objs+['-llapacke','-llapack','-lblas','-o',str(WORK/name)],check=True)
    return WORK/name
