# Notas del usuario sobre las capturas (solo recopilar; no programar aún)

## Constructor de input
1. El menú `Archivo` de dentro del constructor se elimina; su funcionalidad pasa al `Archivo` de arriba a la izquierda (Archivo | Ayuda | Vista).
2. Los demás iconos que están bajo ese `Archivo` pasan a la sección SISTEMA.
3. La sección SISTEMA se renombra a GEOMETRÍA.
4. Se eliminan los iconos `d`, `∠`, `φ`: `Measurement` ya permite medir, fijar o escanear esos parámetros.
5. Los iconos quedan en: Insertar | Borrar | deshacer | rehacer | Symmetry | Measurement.

6. Se añade un icono para mostrar/ocultar átomos. `C` se elimina. `cart` se queda y alterna cartesianas / matriz Z.

## Partículas · Bases
7. Quitar la nota junto al selector de base (en todas las partículas).
8. Subir los números de partículas por espín y añadir ahí el selector de multiplete (doblete, triplete…) de Ocupación/Espín. En electrones, también Count y el guess (Core).
9. Color de pestaña activa: electrón azul, positrón verde, HYDROGEN rosa, PROTON rojo.

## MÉTODO (la sección se llama solo así)
10. Principio: en MÉTODO se eligen tipo de cálculo, niveles de teoría, métodos y umbrales; Telemetry reporta avance, convergencia y certificación. Vale para SCF, OPT, MD, RT-TDDFT y todo método iterativo. En post-SCF los valores pueden darse en la propia pestaña, con Telemetry.
    **Revierte** la decisión del 2026-12-22 («criterios solo en Telemetry»).
11. SCF, primera decisión: ¿Mermin? No: ocupaciones fraccionarias apagadas. Sí: activas. Segunda: método (HF, DFT, ADFT, funcionales y ajustes del icono Teoría), que determina los criterios.
12. Junto al icono Convergencia, un icono Certificación. Ahí van umbral de convergencia y tolerancia de dependencia lineal, solver de la matriz G y base auxiliar. Al final, Save results.
13. Sin valores por ciclo en MÉTODO (fuera la ventana de reporte). Recortar el espacio vacío de abajo.

## Angular y Properties (pide análisis del equipo; grill si hace falta)
14. Angular: redistribuir, quitar lo que no se calcula, hacerla más didáctica; igual Properties.
15. Funciones de Green, MP2, G1PP: auditar (¿G1PP/G2PP son parte de funciones de Green?) y explicar los iconos inferiores.

## Visualización
16. Poco intuitiva; no se selecciona bien el isovalor.
17. «FORMA · qué superficie» pasa a llamarse ISOSUPERFICIE. Izquierda: segunda partícula (si la hay); derecha: electrónica.
18. Vista automática muy mala y las superficies se ven mal. Usar como referencia R9_MP2 (funciona para el usuario), o un esquema tipo Jmol / IQmol / PySCF más profesional.
19. Preguntas: por qué en Fukui no se calculan los mapas de color ni las gráficas de respuesta; cómo se usan Ajustes, Calcular campo (no agrega, «Agregar capa» sí), Final − inicial; vista automática frente al kernel χ de ADPT para el descriptor dual; Imagen ×2 / leyenda.
20. Los planos ya los entiende y le gustan.
21. Analizar los documentos que se guardan al calcular Fukui para recuperar otros campos de DFT conceptual. ¿Qué hay además de ELF? ¿Tienen 2.6.7 o deMon 6.3.5 estas estructuras?

## Dudas abiertas
- `Borrar`: ¿último átomo o los seleccionados?

## Decisiones (2026-12-23)
- G1PP-n se mantiene, rotulado «sin certificación», en la tabla de Koopmans.
- Se quitan G2PP y la segunda fila de selectores.
- Controles del propagador sin efecto ocultos; `PROTON_CI` por defecto (también batch).
- Angular pasa a Properties como tercer bloque.
- Umbrales de MP2, Angular y propagador en MÉTODO; Telemetry solo lectura.
- Punto decimal siempre `.`, nunca `,`.

## Decisiones sobre las hojas (2026-12-23)
MÉTODO: Save results al final de la pestaña; «Umbral G⁺»; en HF ocultar G y base auxiliar; DIIS/damping dentro de Convergence; línea de estado se queda.

Visualización:
- Comparar el mismo orbital en R9 y R10_1 antes de tocar sombreado.
- Un isovalor por partícula (segunda a la izquierda, electrónica a la derecha).
- «Agregar capa» reemplaza, con casilla «mantener». Reducir controles: muchos parecen hacer lo mismo y otros no hacen nada.
- Guardar Fukui en `.agvchk`. Quitar «Curve».
- Campos: primero Fukui y blanduras; después ELF.

Properties y Angular:
- `lmax` va a MÉTODO.
- No ocultar MC_CASCI/MC_CASSCF/PP2: desarrollar la presentación y la selección de parámetros, explicada.
- Renombrar «G1PP ON»; revisar si G1PP y función de Green son redundantes o van en la misma pestaña.
- Angular: mejorar todo el diseño (muy importante), limpiar lo inútil y auditar que se entienda.
- «Agregar capa» sustituye a «Calcular campo»; la vista automática sustituye a «Ajustar».
- `Translucent` se queda. Los nombres de campos se traducen.
- Los contactos van con los campos de densidad, no en Angular. `SELF_ENERGY_CHANNELS` sigue oculto.

## Decisiones de método (2026-12-23)
- Capa abierta: densidad de espín ajustada negativa = 0, por defecto.
- Ajuste: criterio, evitar malos resultados (refinamiento con umbral 1e-8 si se confirma).
- Positrón: se valida en Hartree-Fock; BN y BN-GGA, experimentales. Base de positrón propia en `data/`.
- ADPT: una función define el signo entre especies según sus cargas.
- `RAMAN ADPT` debe quedar utilizable. Oxígeno en rojo.

## Prueba de la GUI de hessiano (2026-12-27)

1. Geometría, tabla: al ensanchar la pestaña queda a la izquierda; centrarla. Alto según el número de átomos; crece al agregar.
2. SCF, «¿Mermin?»: sin pregunta; solo «Thermal occupation». Activo: cálculo tipo Mermin; inactivo: ruta tradicional.
3. SCF, Método: sin enlistar; rótulo «Método» que despliega HF, DFT, ADFT.
4. SCF, Teoría: opciones según thermal occupation y método. HF: las suyas. DFT/ADFT: funcionales (por partícula si hay varias), mallas, puntos, algoritmos para G⁻¹, opciones de hessiano y SCF.
5. SCF, botones Certificación y Convergencia: solo criterios y selectores; quitar los valores por defecto de la derecha.
6. SCF, «step» y «start»: eliminar.
7. SCF y demás pestañas de Método: espacio vacío bajo «guardar resultados».
8. Telemetry SCF, cuadro de energía: poner ahí la gráfica de energía electrónica vs paso; energía sin thermal occupation, Φ con ella.
9. Telemetry: eliminar el botón «Ajustes del método» (`ScfSettingsToggle`). Ajustes y selección van en el input. Lo de rendimiento se escribe en el flujo de salida al terminar los ciclos.
10. OPT: al ejecutar se bloquea la aplicación; debe poder navegarse durante la corrida. Causa (lectura de código): `WinOPT::Step` corre en el hilo de la GUI (`WinOPT.cpp:27,76`); el SCF ya usa un hilo aparte. Además `WinQM::SetTaskMode` deshabilita las demás pestañas (`WinQM.cpp:116`).
11. OPT: mostrar solo las opciones implementadas para el algoritmo elegido (matriz en `REPORTE_OPT.pdf`, sección 5).
12. OPT: gráfica de energía frente a coordenadas elegidas en un selector: una (distancia o ángulo) para curva, dos para superficie. Decidido: ambas en un panel (camino durante OPT; curva o superficie con Scan).
13. Momento dipolar y polarizabilidad: representación didáctica (flecha del dipolo; elipsoide de α; densidad inducida por el campo). Hoy: el dipolo por especie solo se imprime en batch (`JobManager.cpp:1570`) y α es una tabla en ADPT; no hay visualización en el visor.
14. Campos: eliminar «Quantum charge density» (`WinPlot.cpp:492`); las dos densidades ya se grafican juntas, cada una con su transparencia.

### Segunda tanda (2026-12-28; entre paréntesis, el número que dio el usuario)
15 (9). Telemetry: eliminar el botón «Ajustes del método»; ajustes y selección van en el input. Para ahorrar espacio, lo de rendimiento va en el flujo de pruebas al terminar los ciclos. Aclarado: es el botón «Ajustes» del visor, debajo de «Imagen» (no el de Telemetry); la nota 9 («Theory») sigue pendiente.
16 (10). Telemetry SCF, «Convergencia y certificación»: los datos dependen de lo usado (HF/DFT/ADFT, potencial, algoritmo de G⁻¹, algoritmo SCF, grid); certificar también los criterios que dependan de ello.
17 (11). Telemetry Algoritmo: el cambio de densidad RMS va solo en SCF; eliminar la gráfica de mixing y la información de la izquierda; después de esto desaparece «Algoritmo».
18 (12). Telemetry OPT: eliminar «Trayectoria»; el movimiento se ve en el visor principal (aparte de las tres ventanas), con exactamente el mismo formato. En Telemetry: gráfica de energía vs paso de OPT.
19 (13). ADPT, DFT conceptual: añadir la ecuación de Koopmans con ε HOMO/LUMO y cómo se calculan I y A en ADPT; en la tabla usar S⁻¹ en vez de 2η; en gran canónico faltan ecuaciones y qué μ se usa en cada caso; quitar el hueco antes de la tabla de Fukui; lo que sigue a las propiedades condensadas no se entiende (eliminar, o explicar con ecuación o nota); sin hueco bajo la última tabla (el icono queda justo después, sin desplazarse). Si no hay criterios de convergencia o certificación, Telemetry no importa.
20 (14). ADPT, energía de enlace orbital y polarizabilidad: en la ecuación, igualar el braket con ∂ε/∂n; quitar el espacio vacío de debajo.
21 (15). Visualización: como Input Builder, secciones desplegables que se puedan cerrar (campos, parámetros, forma, color). Quitar «qué superficie» y «no cambia la forma»; min-max sirve poco. Luz, Imagen, Ajustes y Caja; desaparece «Plano» junto a Caja. Forma y Color con icono propio de aplicar que genera la superficie con los valores actuales. En Ajustes quitar: Vista automática, final-inicial, campos final/actual, Ajustar y Calcular campo.


## SCF (2026-12-27; diagnóstico, sin cambios de código)
22. Sin mixing ni DIIS el SCF oscila: es la iteración sin amortiguar (ΔE alterna de signo). Agua HF, base MINIMAL-MC-MP2: converge en 91 ciclos; con mixing 0.3 en 41. Falta probar otros sistemas.
    - MIXING es la fracción del Fock **nuevo** (`SCF.cpp:1193`): menor = más amortiguado. El rótulo «Damping fraction» sugiere lo contrario.
23. «Siempre se usa 0.05»:
    - La gráfica MIXING de Telemetry dibuja una línea fija en 0.05 (`Observatory.cpp:952`).
    - Con DIIS encendido (por defecto), el valor baja hasta un piso de 0.05 (`SCF.cpp:686` y `:740`); si se pidió menos, lo **sube** a 0.05.
    - Con DIIS apagado y 0.02 el valor se respeta.
    - Por confirmar: dónde ve el usuario el 0.05 (línea o número).
24. HCl Dirac-VWN (Cl + protón cuántico, DZVP, EPC17-2; protón `PROTON-DZVP`), código actual, máx. 80 ciclos:
    - Sin mixing ni DIIS: oscila entre -458.2966 y -458.0644, no converge.
    - Mixing 0.3: converge en 25. Mixing 0.03: baja sin oscilar, pero no alcanza. Mixing 0.03 + DIIS: 9.
    - Corrida del usuario sin DIIS (2026-09-04): `Fock damping: OFF`; el mixing 0.03 no se aplicaba.
    - Aviso: con `Fock damping` apagado el campo Mixing no tiene efecto y la GUI debería decirlo (por verificar en la GUI).
25. Protón `CC-PVDZ` con la base `CALCULOS_HF_MC/bases/BASIS`: se eliminan las 11 funciones y sale NaN en vez de un error claro.
26. Hecho (2026-12-27): sin línea 0.05 ni su aviso; el piso ya no sube el mixing pedido (`SCF.cpp:686`, `:740`).
27. Mixing en deMon 6.3.5 y 2.6.7-rober (lectura de código, sin corridas):
    - deMon mezcla coeficientes de ajuste de densidad; por defecto -0.3 (dinámico): si la energía no mejora, divide entre 1.5 (piso 0.1). Primer ciclo 1.0; DIIS entra con error < 0.01.
    - 2.6.7 mezcla la densidad, 0.3 fijo en todos los ciclos, sin interruptor ni DIIS; los protones no se mezclan.
    - R10_1 mezcla el Fock y permite apagarlo (`DAMPING OFF`); ahí oscila.
    - Decidido: se deja como está (mixing 0.3); sin mixing dinámico.
