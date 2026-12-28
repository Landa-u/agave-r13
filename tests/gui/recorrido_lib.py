"""Ayudas de las pruebas test_recorrido_*: corre la GUI con el driver (offscreen) desde un .inp real y lee lo que imprime.
Usa solo pasos del driver de master: open click select set tab wait waitfor shot dump (modal_timeout en click). El estado de la GUI se lee del volcado (dump)."""
import sys; sys.path.insert(0,__file__.rsplit("/",1)[0]); import entorno
import json,os,re,shutil,struct,subprocess,sys,tempfile,zlib
from pathlib import Path
import entorno   # config propia
ROOT=Path(__file__).resolve().parents[2]
GUI=Path(os.environ.get('AGAVE_GUI') or ROOT/'src/build-gui/agave').resolve()
MC=ROOT/'tests/mp2/multicomponent/data'
if not GUI.exists(): print('SKIP: binary not built:',GUI); sys.exit(0)
HEAD='GEOMETRY XYZ water.xyz\nBASIS ELECTRON MINIMAL-MC-MP2\nQUANTUM_HYDROGENS NONE\n'
TAIL='TOLERANCE 1e-8\nMAX_CYCLES 100\nOUTPUT res\nEND\n'
SYSTEMS={'hf':HEAD+'GAS ELECTRON ALPHA 5\nGAS ELECTRON BETA 5\nSCF Hartree-Fock\nREFERENCE R\n'+TAIL,
         'dft':HEAD+'AUX_BASIS GENERATED\nGRID 75x302\nGAS ELECTRON ALPHA 5\nGAS ELECTRON BETA 5\nSCF Dirac-VWN\nREFERENCE R\n'+TAIL,
         'uhf':HEAD+'GAS ELECTRON ALPHA 5\nGAS ELECTRON BETA 4\nSCF Hartree-Fock\nREFERENCE U\n'+TAIL}

class Run:
    def __init__(s,system,steps,timeout=420,boot=True,boot_wait=1000):
        s.w=Path(tempfile.mkdtemp(prefix='agave-recorrido-'))
        for f in ('BASIS','water.xyz'): shutil.copy(MC/f,s.w/f)
        (s.w/'job.inp').write_text(SYSTEMS[system])
        pre=[{'do':'open','file':str(s.w/'job.inp')},{'do':'click','target':'text:Setup'},{'do':'click','target':'text:Go'},{'do':'waitfor','target':'SCFStatus','contains':'SCF converged','timeout':max(boot_wait,180000)},{'do':'wait','ms':boot_wait}] if boot else []
        (s.w/'s.json').write_text(json.dumps(pre+steps).replace('{W}',str(s.w)))   # {W}: carpeta de trabajo
        env=dict(os.environ,QT_QPA_PLATFORM='offscreen',AGAVE_LANG='en',AGAVE_BASIS=str(s.w/'BASIS'),AGAVE_DRIVER=str(s.w/'s.json'),OMP_NUM_THREADS='2')
        s.timeout=False
        try: r=subprocess.run([str(GUI)],cwd=s.w,env=env,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=timeout); s.out=r.stdout
        except subprocess.TimeoutExpired as e: s.timeout=True; s.out=(e.stdout or b'').decode() if isinstance(e.stdout,bytes) else (e.stdout or '')
        s.lines=s.out.splitlines()
    def driver(s): return [l for l in s.lines if l.startswith('DRIVER ')]
    def failed(s): return [l for l in s.driver() if ' FAIL' in l]
    def fields(s,field):   # [(min,max)] of the FIELD lines of one field, in order
        return [(float(m.group(1)),float(m.group(2))) for l in s.lines for m in [re.match(r'FIELD \[%s\]: .*range=\[(\S+), (\S+)\]'%re.escape(field),l)] if m]
    def blocked(s): return [l for l in s.failed() if 'blocked the step' in l]   # un modal detuvo el paso
    def dump(s,n='ui'): return json.load(open(s.w/(n+'.json')))   # paso dump con file {W}/<n>.json
    def layers(s,n='ui'): return sum(1 for o in s.dump(n) if o['name']=='LayerRow')   # capas de la lista del plot
    def widget(s,name,n='ui'): return [o for o in s.dump(n) if o['name']==name][0]

def png(path):
    """(ancho,alto,filas de pixeles RGB) de un PNG de 8 bits sin entrelazar; sin PIL."""
    d=open(path,'rb').read();p=8;idat=b''
    while p<len(d):
        n,t=struct.unpack('>I4s',d[p:p+8]);c=d[p+8:p+8+n];p+=12+n
        if t==b'IHDR': w,h,bd,ct=struct.unpack('>IIBB',c[:10]); assert bd==8 and ct in (2,6),(bd,ct)
        elif t==b'IDAT': idat+=c
    ch=3 if ct==2 else 4;raw=zlib.decompress(idat);st=w*ch;rows=[];prev=bytearray(st);q=0
    for _ in range(h):
        f=raw[q];line=bytearray(raw[q+1:q+1+st]);q+=1+st
        for i in range(st):
            a=line[i-ch] if i>=ch else 0;b=prev[i];c=prev[i-ch] if i>=ch else 0
            if f==1: line[i]=(line[i]+a)&255
            elif f==2: line[i]=(line[i]+b)&255
            elif f==3: line[i]=(line[i]+(a+b)//2)&255
            elif f==4:
                pa,pb,pc=abs(b-c),abs(a-c),abs(a+b-2*c);line[i]=(line[i]+(a if pa<=pb and pa<=pc else b if pb<=pc else c))&255
        rows.append(line);prev=line
    return w,h,[[tuple(r[i*ch:i*ch+3]) for i in range(w)] for r in rows]
