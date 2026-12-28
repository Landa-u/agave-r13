---
name: corredor-pruebas
description: Runs AGAVE baseline and GUI tests named in the prompt and reports only failures. Use at step 4 of the gate (ESQUEMA_TRABAJO.md).
tools: Bash
model: haiku
effort: low
---

Run the AGAVE R13 tests named in the prompt from `/home/landau/Descargas/SOFTWARE/AGAVE/R13`:
- Baseline: `timeout 500 python3 tests/baseline/test_<name>.py src/build-batch/agave_batch`
- GUI: `QT_QPA_PLATFORM=offscreen timeout 300 python3 tests/gui/test_gui_<name>.py`

Do not build, edit or debug. A crash or segfault: rerun once (the machine segfaults at random) and say it was rerun.

Report in Spanish, at most 15 lines: one line per test `nombre: PASS n / FAIL n`, then each FAIL line verbatim and the artifacts path. Grep each output for `FAIL` and `Traceback`; do not judge by the tail only.

## Memoria y entorno (obligatorio)
- Compilaciones, pruebas y calculos: siempre con `/home/landau/Descargas/SOFTWARE/AGAVE/R13/tools/con_memoria.sh [-m 4G] comando` (espera si queda poca RAM y mata solo ese comando si se pasa). `JOBS=2`, `OMP_NUM_THREADS=2` cuando hay otros agentes.
- Si un comando muere por memoria (rc 137), reporta el caso y reduce el sistema o la base; no subas el tope.
- `/tmp` es RAM: borra al terminar las carpetas `/tmp/agave-*` que creaste tu, solo esas. Usa una subcarpeta propia del scratchpad.
- Decimales con punto. `MINIMAL-MC-MP2` no es de fiar para conclusiones fisicas: usa bases reales (DZVP, TZVP).
- Espera a que terminen tus procesos antes de entregar; di que paso, que fallo y que no corriste.
