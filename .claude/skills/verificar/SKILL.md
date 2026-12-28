---
name: verificar
description: Compila el batch de AGAVE y corre las pruebas que corresponden a lo modificado; ante un fallo corrige y reintenta (tope 3). Usar tras cambiar codigo en src/ y antes de commitear.
---

1. Correr `python3 tests/verificar.py` (por defecto: archivos tocados vs HEAD, mapa en `tests/mapa_pruebas.csv`). Opciones: `--all`, `--tests a,b`, `--since REF`. Cada corrida deja sus logs en `/tmp/agave-verificar-<uid>/<pid>`; una prueba que pasa de 900 s (`AGAVE_VERIFICAR_TIMEOUT`) cuenta como fallo y las demas siguen.
2. Salida `TODO PASS` (rc 0): listo. Ejecutar `graphify update .` en `src/` y seguir.
3. rc 1 (fallos): leer el log indicado, encontrar la causa en el codigo (no en la prueba), corregir con `ponytail`, volver al paso 1.
4. rc 2: no compila; corregir el primer error y repetir.
5. rc 3 (tope: mismo conjunto de fallos 3 veces): parar. Reportar prueba, log, lo intentado y la hipotesis. No seguir cambiando.

Reglas:
- `verificar.py` tambien revisa el guardrail de comentarios (`tests/guard_comentarios.py`: max 80 caracteres, max 2 lineas seguidas); corregir recortando el comentario, no con excepciones.
- Prohibido editar una prueba, su tolerancia o `tests/referencias/*` para que pase. Si la prueba parece mal, reportarlo y parar.
- No commitear ni hacer push con fallos. Push solo con orden del usuario.
- Un segfault suelto ya se reintenta una vez dentro del script.
- Antes de cerrar una funcion nueva: `python3 tests/verificar.py --all`.
- Pruebas GUI (`tests/gui/`) y `tests/mp2/`, `tests/propagator/` no estan en el script: correrlas aparte con `corredor-pruebas` si el cambio toca esas areas.

## Memoria y entorno (obligatorio)
- Compilaciones, pruebas y calculos: siempre con `/home/landau/Descargas/SOFTWARE/AGAVE/R13/tools/con_memoria.sh [-m 4G] comando` (espera si queda poca RAM y mata solo ese comando si se pasa). `JOBS=2`, `OMP_NUM_THREADS=2` cuando hay otros agentes.
- Si un comando muere por memoria (rc 137), reporta el caso y reduce el sistema o la base; no subas el tope.
- `/tmp` es RAM: borra al terminar las carpetas `/tmp/agave-*` que creaste tu, solo esas. Usa una subcarpeta propia del scratchpad.
- Decimales con punto. `MINIMAL-MC-MP2` no es de fiar para conclusiones fisicas: usa bases reales (DZVP, TZVP).
- Espera a que terminen tus procesos antes de entregar; di que paso, que fallo y que no corriste.
