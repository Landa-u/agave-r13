#!/usr/bin/env python3
"""Guardrail de comentarios sobre lineas anadidas en src/. Uso: sin args (hook, lee json de stdin),
--files a b (diff contra HEAD), --commit-msg ARCHIVO. Salida 2 = viola (el mensaje va a stderr)."""
import json, re, subprocess, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
MAX_LEN, MAX_SEGUIDAS = 80, 2
CODE = ('.cpp', '.h', '.hpp', '.cc')

def anadidas(rel):
    p = ROOT / rel
    if not p.exists(): return []
    if subprocess.run(['git', 'ls-files', '--error-unmatch', rel], cwd=ROOT, capture_output=True).returncode:
        return list(enumerate(p.read_text(errors='ignore').splitlines(), 1))
    d = subprocess.run(['git', 'diff', '-U0', 'HEAD', '--', rel], cwd=ROOT, text=True, capture_output=True).stdout
    out, n = [], 0
    for l in d.splitlines():
        m = re.match(r'@@ -\S+ \+(\d+)', l)
        if m: n = int(m.group(1)); continue
        if l.startswith('+') and not l.startswith('+++'): out.append((n, l[1:])); n += 1
    return out

def comentario(l):
    m = re.search(r'//(.*)$', l) or re.match(r'\s*/\*(.*?)(\*/)?\s*$', l) or re.match(r'\s*\*(?!/)(.*)$', l)
    return m.group(1).strip() if m and 'http' not in l else None

def revisa(rel):
    mal, seg = [], 0
    for n, l in anadidas(rel):
        c = comentario(l)
        solo = c is not None and re.match(r'\s*(//|/\*|\*)', l)
        seg = seg + 1 if solo else 0
        if c and len(c) > MAX_LEN: mal.append(f'{rel}:{n}: comentario de {len(c)} caracteres (max {MAX_LEN})')
        if seg == MAX_SEGUIDAS + 1: mal.append(f'{rel}:{n}: mas de {MAX_SEGUIDAS} lineas seguidas de comentario')
    return mal

def main():
    a = sys.argv[1:]
    if a[:1] == ['--commit-msg']:
        l = Path(a[1]).read_text().splitlines()[0] if Path(a[1]).read_text().strip() else ''
        bad = [] if not l or l[0].islower() or l.startswith(('Merge', 'Revert')) else [f'mensaje de commit debe empezar en minuscula: "{l[:50]}"']
        if len(l) > 100: bad.append('primera linea del mensaje de mas de 100 caracteres')
    else:
        if a[:1] == ['--files']: fs = a[1:]
        else:
            try: fs = [json.load(sys.stdin)['tool_input']['file_path']]
            except Exception: return 0
        fs = [str(Path(f).resolve().relative_to(ROOT)) for f in fs if Path(f).resolve().is_relative_to(ROOT)]
        bad = [m for f in fs if f.startswith('src/') and f.endswith(CODE) for m in revisa(f)]
    if bad:
        print('GUARDRAIL COMENTARIOS (ponytail): comentarios cortos, minusculas, solo logica abstracta.\n' + '\n'.join(bad), file=sys.stderr)
        return 2
    return 0

sys.exit(main())
