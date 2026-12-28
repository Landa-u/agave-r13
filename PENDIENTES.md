# Pendientes R13 (2026-12-28)

Origen: `R10_1` master `490885c` (incluye demon2k, hessiano y visualizacion). La historia, los contratos y el
informe de métodos quedan en `R10_1` (`INFORME_METODOS.pdf`). Contratos de R13: por escribir.

## 0. Arranque
- [ ] Compilar batch y GUI y correr la batería en R13 (línea base).
- [ ] Contratos y esquema de trabajo nuevos; los agentes de `.claude/` aún citan documentos de R10_1.
- [ ] Portar `REPORTE_OPT` / `informe_metodos` solo si se van a mantener aquí.

## 1. Resultados que pueden engañar (hallados al hacer el informe, verificar antes de corregir)
- [ ] RT: un segundo Setup sin repetir SCF arranca de la densidad ya propagada (`Species.cpp` InitRT).
- [ ] Frecuencias: `E0+H` y `E0+G` del log sin ZPE; columnas H y G de la GUI solo térmicas, sin decirlo.
- [ ] Frecuencias con átomos fijos: modos espurios (`Vibrations.cpp`).
- [ ] G1PP-1 (por defecto) no tiene autoenergía: igual a Koopmans; con Kohn-Sham no avisa.
- [ ] OPT con MP2: energía MP2 con gradiente HF.
- [ ] Batch imprime eta = I - A; la GUI define (I - A)/2.
- [ ] MD con Detener pierde estadísticas y RDF; Lanzar quita OPT/frecuencias/RT del .inp sin avisar.
- [ ] RT falla en silencio sin SCF ADFT; el .inp guardado por la GUI no propaga.

## 2. Notas del usuario sobre la GUI (`diseno_gui/NOTAS_USUARIO.md`)
Comparar primero con lo que ya trae la unión de `visualizacion`.
- [ ] Constructor y SCF: notas 3 y 4 (método HF/DFT/ADFT y Teoría según la tabla acordada: HF muestra Hartree-Fock y Hartree-None; DFT/ADFT, Dirac-VWN, Dirac-None, None-None, funcionales por partícula y mallas; opciones SCF y hessiano en los tres).
- [ ] Telemetry: 16.
- [ ] OPT: 12 (energía contra coordenadas, camino y barrido).
- [ ] Properties/ADPT: 13 (dipolo y alfa didácticos).
- [ ] Visualización: 21 (ya sin Ajustes, Ajustar, Calcular campo, Vista automática ni mín–máx; Estado final/inicial se queda; faltan secciones plegables, iconos de aplicar en Forma y Color, y quitar Plano junto a Caja).

## 3. Hojas aprobadas (2026-12-28)
- [ ] `rt-adft-sheet`: primero.
- [ ] `tddft-sheet`: requiere motor nuevo (Casida + Davidson, ADFT-LDA, capa cerrada).

## 4. Científicos abiertos (sin reproducir en R13)
- [ ] SCF: certifica soluciones que no son mínimos en multicomponente; C2, F2 y O2 singlete sin converger.
- [ ] Usuario: ADFT e-p EPC17 (O + 2 protones alfa, cc-pVTZ, mixing 0.6) oscila. No reproducido; falta su .inp.
- [ ] ADPT protónico: 18 eV contra 7.8 eV de ΔSCF (medido 2026-12-18); validar positrón.
- [ ] ADPT: Fukui condensado y polarizabilidad por especie; α(H) +7 %.
- [ ] OPT multicomponente; campo eléctrico estático.
- [ ] Multicomponente: HYDROGEN contra referencia; BN y BN-GGA experimentales.
- [ ] MD multicomponente; IRC y Raman sin GUI.
- [ ] Malla ADFT sin paralelizar.
