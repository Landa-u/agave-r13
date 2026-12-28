#!/usr/bin/env python3
"""Hoja de una funcion nueva: spec json -> diseno_gui/features/<nombre>.html (autocontenida, tema claro/oscuro).
Spec: name, title, summary, keys[{key,value,note}], flow[str], validation[{case,agave,reference,tol,ok}], media[{file,caption}], gui_status."""
import base64,html,json,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
spec=json.loads(Path(sys.argv[1]).read_text()); base=Path(sys.argv[1]).resolve().parent
e=html.escape
def flow(steps):
    w,h,gap=150,46,34; x=10; parts=[]; 
    for i,t in enumerate(steps):
        parts.append(f'<rect x="{x}" y="10" width="{w}" height="{h}" rx="7"/><text x="{x+w/2}" y="{10+h/2+5}" text-anchor="middle">{e(t)}</text>')
        if i<len(steps)-1: parts.append(f'<path d="M{x+w+4} {10+h/2} h{gap-8}" class="ar"/><path d="M{x+w+gap-12} {10+h/2-4} l6 4 l-6 4" class="ar"/>')
        x+=w+gap
    return f'<svg viewBox="0 0 {x} {h+20}" role="img" aria-label="flujo">{"".join(parts)}</svg>'
def media(m):
    p=(base/m['file']).resolve(); mime='image/gif' if p.suffix=='.gif' else 'image/png'
    return f'<figure><img alt="{e(m.get("caption",""))}" src="data:{mime};base64,{base64.b64encode(p.read_bytes()).decode()}"><figcaption>{e(m.get("caption",""))}</figcaption></figure>'
rows=''.join(f'<tr><td>{e(v["case"])}</td><td>{e(str(v["agave"]))}</td><td>{e(str(v["reference"]))}</td><td>{e(str(v["tol"]))}</td><td class="{"ok" if v["ok"] else "no"}">{"PASS" if v["ok"] else "FALLA"}</td></tr>' for v in spec.get('validation',[]))
keys=''.join(f'<tr><td><code>{e(k["key"])}</code></td><td><code>{e(k["value"])}</code></td><td>{e(k.get("note",""))}</td></tr>' for k in spec.get('keys',[]))
doc=f'''<!doctype html><html lang="es"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>{e(spec["title"])}</title>
<style>
:root{{--bg:#f6e7da;--card:#fdf1e6;--ink:#3b2a25;--mut:#7a6558;--acc:#c2501c;--ok:#2f9e6b;--no:#d62839;--line:#e6d2c3}}
@media(prefers-color-scheme:dark){{:root{{--bg:#0B0E14;--card:#12161F;--ink:#D6DAE3;--mut:#8A93A6;--acc:#4FC3F7;--ok:#3DDC97;--no:#FF5C5C;--line:#252C3E}}}}
body{{margin:0;background:var(--bg);color:var(--ink);font:15px/1.5 system-ui,sans-serif}}main{{max-width:980px;margin:0 auto;padding:24px 16px}}
section{{background:var(--card);border:1px solid var(--line);border-radius:10px;padding:16px;margin:16px 0}}h1{{margin:0 0 4px}}h2{{margin:0 0 10px;font-size:15px;letter-spacing:.06em;text-transform:uppercase;color:var(--mut)}}
table{{border-collapse:collapse;width:100%}}td,th{{text-align:left;padding:6px 8px;border-bottom:1px solid var(--line)}}code{{color:var(--acc)}}.ok{{color:var(--ok);font-weight:600}}.no{{color:var(--no);font-weight:600}}
svg{{width:100%;height:auto}}svg rect{{fill:var(--bg);stroke:var(--acc)}}svg text{{fill:var(--ink);font-size:12px}}.ar{{stroke:var(--mut);fill:none}}
img{{max-width:100%;border-radius:8px}}figcaption{{color:var(--mut);font-size:13px}}.scroll{{overflow-x:auto}}
</style></head><body><main>
<h1>{e(spec["title"])}</h1><p>{e(spec["summary"])}</p>
<section><h2>Claves del input</h2><div class="scroll"><table><tr><th>clave</th><th>valor</th><th>nota</th></tr>{keys}</table></div></section>
<section><h2>Flujo del cálculo</h2><div class="scroll">{flow(spec["flow"])}</div></section>
<section><h2>Validación</h2><div class="scroll"><table><tr><th>caso</th><th>AGAVE</th><th>referencia</th><th>tolerancia</th><th></th></tr>{rows}</table></div></section>
<section><h2>En la GUI</h2><p>{e(spec.get("gui_status",""))}</p>{"".join(media(m) for m in spec.get("media",[]))}</section>
</main></body></html>'''
out=ROOT/'diseno_gui/features'/f'{spec["name"]}.html'; out.parent.mkdir(exist_ok=True); out.write_text(doc)
print(out,len(doc)//1024,'KB')
