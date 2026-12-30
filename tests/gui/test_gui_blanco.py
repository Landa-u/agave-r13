#!/usr/bin/env python3
"""Visor en blanco o sin molécula: SCF + ADPT reales desde la GUI (driver, Qt offscreen) y, sobre cada campo
(Fukui, softness, Response, densidades, potenciales), las combinaciones de tipo, paleta, escala, MIN/MAX/STEP e ISO.
Cada caso construye la capa, captura la ventana (framebuffer GL pegado por el driver) y mide en el rectángulo del visor:
fracción de píxeles blancos (< 50 %), molécula en pantalla (su centro dentro del visor y al menos 8 % de su ancho) y que no se cuelgue.
BLANCO_TABLE=1 imprime la tabla caso | blanco | tamaño de la molécula; AGAVE_GUI=<binario> cambia el binario."""
import json,os,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
try: from PIL import Image
except ImportError: print('SKIP: PIL not installed'); sys.exit(0)
from recorrido_lib import Run
import tempfile

RESP=['RESPONSE DENSITY','SPIN RESPONSE DENSITY','RESPONSE CHARGE DENSITY','FUKUI REMOVAL','FUKUI ADDITION','FUKUI AVERAGE','FUKUI DUAL',
      'SOFTNESS REMOVAL','SOFTNESS ADDITION','SOFTNESS AVERAGE']
OTHER=['PARTICLE DENSITY','COULOMB POTENTIAL','EXTERNAL POTENTIAL','XC POTENTIAL','LOCAL KS POTENTIAL','KINETIC ENERGY DENSITY']
TYPES=['Isosurface','Contours','Coloured Iso-Density','Coloured Plane']
DEFAULT=dict(field='FUKUI DUAL',type='Isosurface',scale='Linear',palette='Thermal',style='Solid',min=None,max=None,step=None,iso=None,mesh=None)

def steps(i,c,shot):
    k={**DEFAULT,**c}; s=[]
    def put(t,v):
        if v is not None: s.append({'do':'set','target':t,'value':str(v)})
    put('PlotType',k['type']); put('PlotScale',k['scale']); put('PlotPalette',k['palette']); put('PlotStyle',k['style']); put('PlotMesh',k['mesh'])
    s.append({'do':'select','item':k['field']})
    for t,n in (('PlotMin','min'),('PlotMax','max'),('PlotStep','step'),('PlotIsoPositive','iso')): put(t,k[n])
    s+=[{'do':'click','target':'PlotBuild','ms':1500},{'do':'shot','file':'{W}/c%03d.png'%i},{'do':'dump','file':'{W}/v%03d.json'%i,'only':'Viewer'}]
    return s+[{'do':'click','target':'LayerClear','ms':300}]

def measure(png,rect,mol):
    """(fracción blanca del visor, ancho de la molécula en pantalla como fracción del visor, su centro cae dentro)."""
    x,y,w,h=rect; im=Image.open(png).convert('RGB').crop((x,y,x+w,y+h))
    white=sum(1 for p in (im.get_flattened_data() if hasattr(im,'get_flattened_data') else im.getdata()) if min(p)>235)
    if not mol: return white/(w*h),0.0,False
    x0,y0,x1,y1=mol; cx,cy=(x0+x1)/2,(y0+y1)/2
    return white/(w*h),max((x1-x0)/w,(y1-y0)/h),0<=cx<=w and 0<=cy<=h

def group(cases,boot_wait=8000):
    """Corre los casos en una GUI; si un caso cuelga la GUI, lo anota y sigue con los demás en otra. Devuelve [(caso,blanco,visible,estado)]."""
    out=[];todo=list(cases)
    while todo:
        st=[{'do':'wait','ms':boot_wait},{'do':'tab','text':'ADPT'},{'do':'click','target':'ConceptualCompute'},{'do':'waitfor','target':'ConceptualStatus','contains':'Energías en eV','timeout':180000},{'do':'wait','ms':1500},{'do':'dump','file':'{W}/ui.json'}]
        for i,c in enumerate(todo): st+=steps(i,c,True)
        w=boot_wait
        while True:
            st[0]['ms']=w
            r=Run('dft',st,timeout=120+8*len(todo))
            if any('ConceptualCompute FAIL' in l for l in r.failed()) and w<40000: w*=2; continue   # el SCF del arranque no terminó
            break
        rect=[o for o in r.dump() if o['class']=='Viewer'][0]['rect'] if (r.w/'ui.json').exists() else None
        done=0
        for i,c in enumerate(todo):
            png=r.w/('c%03d.png'%i)
            if not png.exists() or rect is None: break
            mol=json.load(open(r.w/('v%03d.json'%i)))[0].get('molecule'); wh,size,inside=measure(png,rect,mol)
            out.append((c,wh,size,'ok' if wh<0.5 and inside and size>=0.08 else ('blanco' if wh>=0.5 else 'sin molécula'))); done+=1
        if done<len(todo):
            out.append((todo[done],None,None,'cuelga' if r.timeout else 'sin captura')); done+=1
        todo=todo[done:]
    return out

def name(c): return ' '.join('%s=%s'%(k,v) for k,v in c.items())

def main():
    full=bool(os.environ.get('BLANCO_FULL'))   # BLANCO_FULL=1: los 200 casos; por defecto un subconjunto de cada familia
    PAL=['Thermal','Blue','Red','Green','Viridis','Magma','Blue-white-red','Green-white-purple','Custom']
    groups=[]
    fields=RESP+OTHER if full else ['FUKUI DUAL','SOFTNESS AVERAGE','RESPONSE CHARGE DENSITY','PARTICLE DENSITY','COULOMB POTENTIAL','EXTERNAL POTENTIAL','XC POTENTIAL','LOCAL KS POTENTIAL']
    groups.append([dict(field=f,type=t) for f in fields for t in TYPES])
    groups.append([dict(type=t,palette=p,scale=s) for t in (TYPES[1:] if full else ['Coloured Plane']) for p in (PAL if full else PAL[::2]) for s in ('Linear','Symmetric signed','Signed log')])
    lim=[dict(type=t,min=a,max=b,step=c) for t in TYPES[1:] for (a,b,c) in ((0.3,0.3,0.1),(0.5,-0.5,0.1),(-10000,10000,100),(0,1e-9,1e-10),(5,6,0.1),(-1,1,10000),(-10000,10000,0.001),(-1,1,1e-9))]
    lim+=[dict(type=t,scale=s,min=a,max=b,step=0.1) for t in TYPES[1:] for s in ('Symmetric signed','Signed log') for (a,b) in ((0,1),(-1,0),(0,0),(1e-9,2e-9))]
    lim+=[dict(type='Isosurface',iso=a) for a in (10000,1e-10,0,0.02,5)]   # un solo isovalor +-
    lim+=[dict(type=t,field=f,mesh=m) for t in ('Isosurface','Coloured Plane') for f in ('FUKUI DUAL','PARTICLE DENSITY') for m in (0.1,2.0,10.0)]
    groups.append(lim)
    rows=[];hang=[]
    for g in groups:
        for c,wh,lit,ss in group(g):
            rows.append((c,wh,lit,ss))
    bad=[r for r in rows if r[3]!='ok']
    if os.environ.get('BLANCO_TABLE'):
        for c,wh,lit,ss in rows: print('%-12s white=%s molecule=%s | %s'%(ss,'-' if wh is None else '%.2f'%wh,'-' if lit is None else '%.2f'%lit,name(c)))
    for c,wh,lit,ss in bad: print('FAIL',ss,name(c))
    assert not bad,'%d de %d casos con el visor en blanco, sin molécula o colgado'%(len(bad),len(rows))
    print('Visor: %d casos (campos x tipos, paletas x escalas, límites de MIN/MAX/STEP/ISO, malla): ni blanco ni sin molécula: PASS'%len(rows),flush=True)

if __name__=='__main__': main()
