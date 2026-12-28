---
name: gui-driver
description: Maneja la GUI de AGAVE en modo offscreen (abrir input, pestañas, botones, campos, capturas) con un guion json. Usar para ver o probar la GUI sin pedirle al usuario que la abra.
---

1. Leer `diseno_gui/FEATURE_MAP.md` (generado: pestañas, docks, controles con su selector). Regenerar con `python3 tests/gui/ui_to_featuremap.py` tras cambiar la GUI.
2. Escribir un guion json (lista de pasos) y correr desde un directorio con el `.xyz` y `BASIS` del input:
   `QT_QPA_PLATFORM=offscreen AGAVE_LANG=en AGAVE_BASIS=<BASIS> AGAVE_DRIVER=<guion.json> src/build-gui/agave 2>&1 | grep DRIVER`
   Salida: `DRIVER <n> <paso> <target> ok|FAIL: motivo`; rc 1 si algun paso falla. Compilar antes: `cd src/build-gui && make -j8`.
3. Ver las capturas con Read sobre el png.

Pasos (`"do"`): `open` (file), `select` (item: campo de la lista del plot, p. ej. `PARTICLE DENSITY`), `tab` (text, target opcional = tabwidget), `dock` (text), `click` (target), `set` (target, value; combo por texto, check true/false), `wait` (ms), `resize` (w, h; 1366x768 = pantalla mínima), `waitfor` (target, contains, timeout), `shot` (file, target opcional), `dump` (file, only=Clase opcional; el visor trae `molecule` en píxeles; tablas y árboles traen `clipped`: textos cortados por el ancho de su columna).
Modales: todo paso acepta `modal` (`accept`|`reject`), `modal_delay` (ms, 300), `modal_timeout` (ms, 5000) y `modal_shot` (png del dialogo). Un modal no pedido hace fallar el paso (`blocked the step`); `modal` sin dialogo tambien falla.

Selector `target`: objectName, `text:<texto del boton>` o `class:<Clase>` (p. ej. `class:WinADPT`; `shot` con target captura ese panel aunque no se vea en la ventana). Sin objectName ni texto no hay selector: agregar `setObjectName` en el codigo.
`AGAVE_SELFTEST_OPEN=<inp> AGAVE_DUMP_UI=<json>` vuelca todos los widgets sin guion.
Limites: offscreen no soporta raise()/ventanas flotantes reales; un dock oculto se muestra con `dock`.

GIF y hojas:
- `python3 tests/gui/agave_driver.py guion.json --cwd <dir> --basis <BASIS> --gif salida.gif`: corre el guion y arma el GIF con los `shot` (campo `caption` de cada paso).
- `python3 tests/gui/feature_sheet.py diseno_gui/features/<funcion>.json`: hoja HTML autocontenida (claves, flujo, validacion, GIF). Spec de ejemplo: `diseno_gui/features/adpt-roks-orbitales.json`. Poner en `validation` solo resultados medidos; lo que no cumple va con `ok:false`.
