#!/usr/bin/env python3
"""Compila el batch y corre las pruebas que corresponden a los archivos tocados (tests/mapa_pruebas.csv).
Uso: verificar.py [--all] [--tests a,b] [--since REF]. Salida: 0 todo PASS, 1 fallos, 2 no compila, 3 tope de intentos."""
import argparse, csv, fnmatch, hashlib, os, re, signal, subprocess, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
BIN = ROOT / 'src/build-batch/agave_batch'
BASE = Path(os.environ.get('TMPDIR', '/tmp')) / f'agave-verificar-{os.getuid()}'
LOGS = BASE / str(os.getpid())   # logs de esta corrida
INTENTOS = BASE / f'intentos-{hashlib.md5(str(ROOT).encode()).hexdigest()[:8]}.txt'   # uno por arbol
TIMEOUT = float(os.environ.get('AGAVE_VERIFICAR_TIMEOUT', 900))
MAX_INTENTOS = 3
ALL = ['dump_state', 'input_roundtrip', 'parser_aliases', 'workflows', 'static_slater', 'proton_clusters', 'scf_criteria', 'scf_rescate', 'scf_ruido',
       'opt_criteria', 'opt_reinicio', 'opt_roks', 'roks', 'romp2', 'mermin_roks', 'frac_scf', 'adpt_ia', 'adpt_ia_difusa', 'adpt_ia_roks', 'adpt_hf', 'adpt_tesis', 'adpt_tesis_o2roks', 'adpt_tesis_nh2', 'adpt_tesis_nh2_roks',
       'adpt_2005', 'adpt_fukui_2008', 'adpt_polar_ff', 'adpt_alfa_continua', 'adpt_guardas', 'fukui_condensed', 'aux_guard',
       'delta_scf', 'mp2_audit', 'proton_affinity', 'mermin_gradient', 'mermin_reintento', 'mermin_opt', 'mermin_checkpoint', 'md_termostatos', 'md_demon', 'md_input', 'md_mermin', 'roks_oh', 'ts', 'ts_rutas', 'irc', 'irc_hcn', 'engine', 'hessian', 'vibrations_modelo', 'vibrations', 'vibrations_nh3', 'thermo', 'gradient_multicomponent', 'nmr', 'raman', 'positron_scf', 'positron_bn', 'rt_adft', 'rt_aviso', 'grid_radial', 'open_shell_corr', 'hydrogen_neo', 'adpt_multi', 'adpt_rechazos', 'adpt_fukui_orden', 'tddft']

def sh(cmd, **kw):
    return subprocess.run(cmd, cwd=ROOT, text=True, capture_output=True, **kw)

def tocados(since):
    ref = since or 'HEAD'
    files = set(sh(['git', 'diff', '--name-only', ref]).stdout.split())
    files |= set(sh(['git', 'ls-files', '--others', '--exclude-standard']).stdout.split())
    return sorted(files)

def seleccion(files):
    reglas = list(csv.DictReader(open(ROOT / 'tests/mapa_pruebas.csv')))
    out = []
    for f in files:
        for r in reglas:
            if fnmatch.fnmatch(f, r['patron']):
                for p in r['pruebas'].split():
                    p = re.sub(r'^test_|\.py$', '', Path(f).name) if p == '@self' else p
                    if p not in out: out.append(p)
                break
    return out

def compila():
    d = ROOT / 'src/build-batch'; d.mkdir(exist_ok=True)
    subprocess.run(['qmake', '../agave_batch.pro'], cwd=d, capture_output=True)
    r = subprocess.run(['make', '-j8'], cwd=d, text=True, capture_output=True)
    if r.returncode:
        err = [l for l in (r.stdout + r.stderr).splitlines() if re.search(r'error|undefined reference|\*\*\*', l)]
        print('NO COMPILA\n' + '\n'.join(err[:30])); return False
    return True

def lanza(cmd, env):
    """(rc, salida); al agotar TIMEOUT mata el grupo entero (la prueba y sus agave_batch) y devuelve rc 'timeout'."""
    p = subprocess.Popen(cmd, cwd=ROOT, env=env, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, start_new_session=True)
    try:
        out = p.communicate(timeout=TIMEOUT)[0]
        return p.returncode, out
    except BaseException as e:
        os.killpg(p.pid, signal.SIGKILL)
        out = p.communicate()[0]
        if not isinstance(e, subprocess.TimeoutExpired): raise
        return 'timeout', out + f'\nTimeoutError: mas de {TIMEOUT:g} s\n'

def corre(t):
    env = dict(os.environ, AGAVE_LANG='en', AGAVE_NUCLEAR_BASIS=str(ROOT / 'data/NUCLEAR_BASIS/PB45_AGAVE'))
    script = ROOT / f'tests/baseline/test_{t}.py'
    if not script.exists(): return None, f'no existe {script.name}'
    for k in range(2):
        rc, out = lanza(['python3', str(script), str(BIN)], env)
        if rc in (-11, 139) and k == 0: continue
        break
    (LOGS / f'{t}.log').write_text(out)
    return rc, out

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--all', action='store_true'); ap.add_argument('--tests'); ap.add_argument('--since')
    a = ap.parse_args()
    LOGS.mkdir(parents=True, exist_ok=True)
    files = tocados(a.since)
    tests = ALL if a.all else a.tests.split(',') if a.tests else seleccion(files)
    print(f'archivos tocados: {len(files)}; pruebas: {" ".join(tests) or "(ninguna)"}')
    if not compila(): return 2
    fallos = []
    g = subprocess.run(['python3', str(ROOT / 'tests/guard_comentarios.py'), '--files', *files], cwd=ROOT, text=True, capture_output=True)
    if g.returncode:
        fallos.append('guard_comentarios'); print('guard_comentarios: FAIL\n  ' + g.stderr.strip().replace('\n', '\n  '))
    for t in tests:
        rc, out = corre(t)
        if rc == 0: print(f'{t}: PASS'); continue
        fallos.append(t)
        if rc is None: print(f'{t}: FAIL ({out})'); continue
        mal = [l for l in out.splitlines() if re.search(r'FAIL|Traceback|Error|assert', l)]
        print(f'{t}: FAIL rc={rc}\n  ' + '\n  '.join(mal[-8:]) + f'\n  log: {LOGS / (t + ".log")}')
    estado = INTENTOS
    clave = ' '.join(sorted(fallos))
    if not fallos:
        estado.unlink(missing_ok=True); print('TODO PASS'); return 0
    previo = estado.read_text().split('|') if estado.exists() else ['', '0']
    n = int(previo[1]) + 1 if previo[0] == hashlib.md5(clave.encode()).hexdigest() else 1
    estado.write_text(f'{hashlib.md5(clave.encode()).hexdigest()}|{n}')
    print(f'FALLAN: {clave}; intento {n}/{MAX_INTENTOS}')
    if n >= MAX_INTENTOS:
        print('TOPE DE INTENTOS: mismo conjunto de fallos; dejar de corregir y reportar'); return 3
    return 1

sys.exit(main())
