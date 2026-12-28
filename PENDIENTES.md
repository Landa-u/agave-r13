# Pendientes R13 (2026-12-28)

Origen: `R10_1` master `490885c` (incluye demon2k, hessiano y visualizacion). La historia, los contratos y el
informe de métodos quedan en `R10_1` (`INFORME_METODOS.pdf`). Contratos de R13: por escribir.

## 0. Arranque
- [ ] Compilar batch y GUI y correr la batería en R13 (línea base).
- [ ] Contratos y esquema de trabajo nuevos; los agentes de `.claude/` aún citan documentos de R10_1.
- [ ] Portar `REPORTE_OPT` / `informe_metodos` solo si se van a mantener aquí.

## 1. Resultados que pueden engañar (hallados al hacer el informe, verificar antes de corregir)
- [ ] RT: comprobar que el .inp guardado por la GUI propaga (cambio hecho, sin probar).

## 2. Notas del usuario sobre la GUI (`diseno_gui/NOTAS_USUARIO.md`)
Comparar primero con lo que ya trae la unión de `visualizacion`.
- [ ] OPT: probar la gráfica de coordenadas con un Scan.

## 3. Hojas aprobadas (2026-12-28)
- [ ] `rt-adft-sheet`: hecho MÉTODO (requisitos, κ, botones, reinicio). Falta Telemetry y visor (Δρ, hilo aparte).
- [ ] `tddft-sheet`: motor y batch hechos (`TDDFT ON`, `TD_*`, prueba `tddft`). Falta GUI, Telemetry, densidades;
      triplete sin referencia externa.

## 4. Científicos abiertos (sin reproducir en R13)
- [ ] SCF: certifica soluciones que no son mínimos en multicomponente; C2, F2 y O2 singlete sin converger.
- [ ] Usuario: ADFT e-p EPC17 (O + 2 protones alfa, cc-pVTZ, mixing 0.6) oscila. No reproducido; falta su .inp.
- [ ] ADPT protónico: 18 eV contra 7.8 eV de ΔSCF (medido 2026-12-18); validar positrón.
- [ ] ADPT: Fukui condensado y polarizabilidad por especie; α(H) +7 %.
- [ ] OPT multicomponente; campo eléctrico estático.
- [ ] Multicomponente: HYDROGEN contra referencia; BN y BN-GGA experimentales.
- [ ] MD multicomponente; IRC y Raman sin GUI.
- [ ] Malla ADFT sin paralelizar.
