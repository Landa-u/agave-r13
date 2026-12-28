#!/usr/bin/env python3
"""Corre un guion del driver de la GUI (offscreen) y arma un GIF con los pasos 'shot' y su 'caption'.
Uso: agave_driver.py guion.json [--cwd DIR] [--basis ARCHIVO] [--gif salida.gif] [--ms 1400]"""
import argparse,json,os,subprocess,sys
from pathlib import Path
from PIL import Image,ImageDraw,ImageFont
ROOT=Path(__file__).resolve().parents[2]
ap=argparse.ArgumentParser()
ap.add_argument('script'); ap.add_argument('--cwd',default='.'); ap.add_argument('--basis'); ap.add_argument('--gif'); ap.add_argument('--ms',type=int,default=1400)
ap.add_argument('--gui',default=str(ROOT/'src/build-gui/agave'))
a=ap.parse_args()
script=Path(a.script).resolve(); steps=json.loads(script.read_text())
env=dict(os.environ,QT_QPA_PLATFORM='offscreen',AGAVE_LANG='en',AGAVE_DRIVER=str(script))
if a.basis: env['AGAVE_BASIS']=str(Path(a.basis).resolve())
r=subprocess.run([a.gui],cwd=a.cwd,env=env,text=True,capture_output=True,timeout=600)
for l in r.stderr.splitlines():
    if l.startswith('DRIVER '): print(l)
if r.returncode: print('FALLO rc=%d'%r.returncode); sys.exit(r.returncode)
if a.gif:
    shots=[(s['file'],s.get('caption','')) for s in steps if s.get('do')=='shot']
    if not shots: print('sin pasos shot: no hay GIF'); sys.exit(1)
    try: font=ImageFont.truetype('/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf',18)
    except OSError: font=ImageFont.load_default()
    ims=[Image.open(f).convert('RGB') for f,_ in shots]
    W=min(max(i.width for i in ims),1000)
    ims=[i.resize((W,int(i.height*W/i.width))) for i in ims]; H=max(i.height for i in ims)+40; frames=[]
    for im,(_,cap) in zip(ims,shots):
        fr=Image.new('RGB',(W,H),(11,14,20)); fr.paste(im,(0,0))
        ImageDraw.Draw(fr).text((10,H-30),cap,fill=(214,218,227),font=font); frames.append(fr)
    frames[0].save(a.gif,save_all=True,append_images=frames[1:],duration=a.ms,loop=0,optimize=True)
    print('GIF',a.gif,len(frames),'cuadros')
