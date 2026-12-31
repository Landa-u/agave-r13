# Pendientes R13 (2026-12-28)

Origen: `R10_1` master `490885c` (incluye demon2k, hessiano y visualizacion). La historia, los contratos y el
informe de métodos quedan en `R10_1` (`INFORME_METODOS.pdf`). Contratos de R13: por escribir.

## 0. Arranque
- [ ] Compilar batch y GUI y correr la batería en R13 (línea base).
- [ ] Contratos y esquema de trabajo nuevos; los agentes de `.claude/` aún citan documentos de R10_1.
- [ ] Portar `REPORTE_OPT` / `informe_metodos` solo si se van a mantener aquí.

## 1. Resultados que pueden engañar (hallados al hacer el informe, verificar antes de corregir)
- [x] Scan 3×2 con tolerancias OPT por defecto (repetido 2026-12-31, agua STO-3G): 6/6 puntos en 158 s, `certification.csv` de 15 MB, trayectoria completa.

## 2. Notas del usuario sobre la GUI (`diseno_gui/NOTAS_USUARIO.md`)
Comparar primero con lo que ya trae la unión de `visualizacion`.

## 3. Hojas aprobadas (2026-12-28)
- [ ] `rt-adft-sheet`: hecho MÉTODO (requisitos, κ, botones, reinicio). Hecho Telemetry y visor (Δρ, flecha Δμ, redibujo). Hecho propagar en hilo aparte y bloquear geometría y base durante la corrida.
- [ ] `tddft-sheet`: motor, batch, MÉTODO, Telemetry y visor hechos (pruebas `tddft` y `test_gui_tddft`). Falta:
      triplete sin referencia externa. La tabla de Telemetry se rellena al reabrir un `.agvchk` (2026-12-31).

## 4. Científicos abiertos (sin reproducir en R13)
- [ ] SCF: certifica soluciones que no son mínimos en multicomponente; C2 singlete solo certifica con Mermin
      (F2 converge con Mermin; O2 con el rescate, según pc2; sin certificar queda el mejor intento).
- [ ] Usuario: ADFT e-p EPC17 (O + 2 protones alfa, cc-pVTZ, mixing 0.6) oscila. No reproducido; falta su .inp.
- [ ] ADPT protónico: el HOMO coincide con ΔSCF (prueba `adpt_protonico`); falta el LUMO y validar positrón.
- [ ] ADPT: Fukui condensado y polarizabilidad por especie; α(H) +7 %.
- [ ] OPT multicomponente: pruebas con protón y positrón unidas (2026-12-29); falta el campo eléctrico estático.
- [ ] Multicomponente: HYDROGEN contra referencia; BN y BN-GGA experimentales.
- [ ] MD multicomponente; IRC y Raman sin GUI.
- [x] Malla ADFT en paralelo (unida 2026-12-29); el motor de integrales no escala más allá de 2 hilos.

## 5. Plan para la primera versión de R13 (2026-12-28, aprobado)
- [x] RT-ADFT en hilo aparte (2026-12-29).
- [x] Guardar excitaciones TD-DFT en `.agvchk` (2026-12-29).
- [x] Triplete H2 en x: era el impulso de la prueba, no el codigo; RT avisa si el impulso es grande (2026-12-30).
- [x] Batería completa (2026-12-31): 82 pruebas del motor y 53 de GUI y demás suites pasan.
- [x] Límites de tiempo: `scf_estabilidad` admite 1800 s por caso (`h3o_roks_2a1b` tarda 9-12 min). `tddft_triplete` tarda 60-70 min: correr aparte, sin límite corto.
- [x] Notas del usuario revisadas en la GUI (2026-12-31, rama `tarea/gui_notas`). Pestañas, espacios vacíos, textos en
      inglés y borde de las superficies corregidos en `tarea/gui_detalles`. Queda: el diagrama del propagador no cabe a lo ancho. La base de protón CC-PVDZ ya da un error claro, no NaN.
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
- [x] Green: el último resultado se guarda en el `.agvchk` (2026-12-31).
- [x] Frecuencias y ADPT en hilo propio (2026-12-29).
- [ ] ADPT: «Detener» actúa al terminar la etapa; el motor no tiene puntos de interrupción.
- [ ] Autoprueba `AGAVE_SELFTEST_CDFT`: agotó 200 s sin salida (causa sin revisar).

## Chat1: unión del 2026-12-31
En `master`: `scf_mejor_fix`, `integrales` y `union_adpt`; `bin/` al día. `h3o_roks_2a1b` da lo mismo con y sin la unión.

Después:
- [ ] Integrales: paralelizar `FittingVector` y `TwoParticleMatrixDF`; medir en pc2 (la caída con más de 2 hilos no se
      reprodujo en LANDAU).
- [ ] `mermin_reintento` en pc2: allí falla su premisa.
- [ ] Umbral 1e-5 del refinamiento: único valor probado; OH a 10 K solo con 1 hilo.
- [ ] Decisiones D1-D4 de `modelo/md_multicomponente.md` (usuario).
- [ ] Falta el `.inp` de EPC17 (usuario).
- [ ] pc2: revisar `tarea/adpt_fukui` (`f036d77`), solo prueba: el +7 % de α(H) es de la malla.

## Chat2: pasado a chat1 (cerrado 2026-12-30)
Nada corriendo. En `master`: `scan`, `md_mc`, `malla`, `traspaso_pc2` (hasta 7fbed92) y la fila de `SCF_STAGNATION` en la GUI.
Las 31 pruebas del motor que tocaban pasan; `h3o_roks_2a1b` da lo mismo con y sin la unión (13-14 min con carga).
- [ ] GUI: Telemetría dice «rutas 0/8» si la corrida acaba en Warning, aunque R1 y R2 estén certificadas (`Observatory.cpp`).
- [ ] GUI: MP2 muestra referencia U y en capa cerrada usa R; solo se ve en el informe.
- [ ] GUI: el diagrama de estados del propagador no cabe a lo ancho.
- [ ] GUI: textos en inglés («GRID CHECK PASSED», rótulos de Telemetría, «G1PP: Warning»).
- [ ] Límite de 900 s de `verificar.py`: con carga cortó `raman`, `adpt_multi`, `scf_rescate` y `scf_estabilidad`; todas pasan
      con más tiempo. El caso `h3o_roks_2a1b` tiene además su propio límite de 900 s.
- [ ] pc2: batería completa; revisar `tarea/positron_ch3cl` (`dc7cd1b`) y la nota `gibbs-a-landau`, sin unir.
- [ ] Decidir si se suben `informes/*proton*` y `diseno_gui/tutorial-sheet.mjs`; son de otras sesiones y no tienen respaldo.
