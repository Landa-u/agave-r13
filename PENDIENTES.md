# Pendientes R13 (2026-12-28)

Origen: `R10_1` master `490885c` (incluye demon2k, hessiano y visualizacion). La historia, los contratos y el
informe de métodos quedan en `R10_1` (`INFORME_METODOS.pdf`). Contratos de R13: por escribir.

## 0. Arranque
- [ ] Compilar batch y GUI y correr la batería en R13 (línea base).
- [ ] Contratos y esquema de trabajo nuevos; los agentes de `.claude/` aún citan documentos de R10_1.
- [ ] Portar `REPORTE_OPT` / `informe_metodos` solo si se van a mantener aquí.

## 1. Resultados que pueden engañar (hallados al hacer el informe, verificar antes de corregir)
- [ ] Scan 3×2 con tolerancias OPT por defecto: no terminó en 5 min y `opt.certification.csv` llegó a 156 MB; falta el punto 6 en `_opt_trajectory.xyz`.

## 2. Notas del usuario sobre la GUI (`diseno_gui/NOTAS_USUARIO.md`)
Comparar primero con lo que ya trae la unión de `visualizacion`.

## 3. Hojas aprobadas (2026-12-28)
- [ ] `rt-adft-sheet`: hecho MÉTODO (requisitos, κ, botones, reinicio). Hecho Telemetry y visor (Δρ, flecha Δμ, redibujo). Hecho propagar en hilo aparte y bloquear geometría y base durante la corrida.
- [ ] `tddft-sheet`: motor, batch, MÉTODO, Telemetry y visor hechos (pruebas `tddft` y `test_gui_tddft`). Falta:
      triplete sin referencia externa. La tabla de Telemetry no se rellena al reabrir un `.agvchk`.

## 4. Científicos abiertos (sin reproducir en R13)
- [ ] SCF: certifica soluciones que no son mínimos en multicomponente; C2, F2 y O2 singlete sin converger.
- [ ] Usuario: ADFT e-p EPC17 (O + 2 protones alfa, cc-pVTZ, mixing 0.6) oscila. No reproducido; falta su .inp.
- [ ] ADPT protónico: 18 eV contra 7.8 eV de ΔSCF (medido 2026-12-18); validar positrón.
- [ ] ADPT: Fukui condensado y polarizabilidad por especie; α(H) +7 %.
- [ ] OPT multicomponente: pruebas con protón y positrón unidas (2026-12-29); falta el campo eléctrico estático.
- [ ] Multicomponente: HYDROGEN contra referencia; BN y BN-GGA experimentales.
- [ ] MD multicomponente; IRC y Raman sin GUI.
- [x] Malla ADFT en paralelo (unida 2026-12-29); el motor de integrales no escala más allá de 2 hilos.

## 5. Plan para la primera versión de R13 (2026-12-28, aprobado)
- [x] RT-ADFT en hilo aparte (2026-12-29).
- [x] Guardar excitaciones TD-DFT en `.agvchk` (2026-12-29).
- [x] Triplete H2 en x: era el impulso de la prueba, no el codigo; RT avisa si el impulso es grande (2026-12-30).
- [ ] Batería completa sin carga; `raman` y `ts_rutas` excedieron 900 s (2 h).
- [ ] Comprobar en la GUI las notas del usuario (1 h).
- [x] Properties y Angular según la hoja aprobada (2026-12-29): propagador, MP2 y tablas de Angular.
- [x] Scan lento: el SCF estancado pasa antes al rescate (rama `tarea/scan`, 513 s a 286 s; CSV 32 MB a 17 MB).
- [x] `mermin_reintento`: OH a 10 K certificaba por azar un estado 5.8e-4 Eh más alto (π a medio llenar). Ahora avisa;
      `LEVEL_SHIFT 0.2` (campo nuevo en Convergence) o `DIIS OFF` llegan al bajo. El algoritmo no cambia.
- [ ] OH a 10 K: la energía de ese estado oscila ~1e-7 Eh entre ciclos con residuo 1e-8 (causa sin encontrar).
- Obsidian y ciencia: fuera de momento; se decide al cerrar la primera versión.

## 6. Métodos por migrar o ampliar (después de la primera versión)
- De `2.6.7-rober`: RTADPT y Ehrenfest, LFT, Fukui nuclear y 2º orden alquímico, KKR/RSGF, ZSCF.
- Con motor y sin GUI: Raman, IRC, NMR.
- Ampliaciones: ELF, campo estático en OPT, 5d/7f, Hessiano ROKS en ADPT, Hessiano nuclear analítico,
  funcionales con temperatura, PP2 del propagador, CASCI/CASSCF.

## Regla (2026-12-28, usuario)
Todo cálculo corre en su propio hilo (o proceso): la ventana nunca se bloquea. Vale para cada método o ruta nueva,
con avance visible, «Detener», y bloqueo de lo que el cálculo está usando.
- [x] Green en hilo propio y hoja `green-sheet` construida (2026-12-29).
- [x] GAPP::SOERI: desfase multiespecie corregido (2026-12-29). Afectaba al electrón en todos los G1PP
      y al protón en P3, G1PP-3 y P4; esos valores anteriores no sirven. Prueba `gapp_especies`.
- [ ] Green: el resultado no se guarda en el `.agvchk`.
- [x] Frecuencias y ADPT en hilo propio (2026-12-29).
- [ ] ADPT: «Detener» actúa al terminar la etapa; el motor no tiene puntos de interrupción.
- [ ] Autoprueba `AGAVE_SELFTEST_CDFT`: agotó 200 s sin salida (causa sin revisar).
