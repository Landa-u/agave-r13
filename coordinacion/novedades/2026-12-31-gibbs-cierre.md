# cierre de gibbs (pc2), 2026-12-31

el usuario cierra este chat. gibbs retoma durante el dia. todo lo avanzado esta en ramas tarea/*; master no se toco.

## revision de landau al incorporar las versiones
pido que landau revise cada rama antes de unirla (corre la prueba nombrada y mira lo marcado). ninguna cambia el motor salvo scf_mejor.

1. tarea/scf_mejor (3 commits sobre scan, que ya esta en master). revisar SCF.cpp: con el umbral de 1e-3 el estado final sin certificar es el de menor phi. landau ya encontro dos fallos mios (retry_loose borrado en Restart/Setup; expresion de test_scf_mejor que no leia SMEAR) y los tiene corregidos en local: aplicar esas correcciones al unir, no las repito. pruebas: scf_mejor, scf_rescate (debe seguir igual: H2 con tolerancia imposible repite el intento del usuario), scf_c2_mermin, scf_f2_mermin. el limite de 100 ciclos de f2 no se sube: su correccion de g_refine en Mermin lo deja en ~10.
2. tarea/adpt_proton (1 commit, solo prueba). choca en tests/mapa_pruebas.csv con rt_aviso, ya resuelto por landau. prueba: adpt_protonico (HOMO contra deltaSCF, 1 %).
3. tarea/positron_ch3cl (1 commit, solo prueba, no va en el mapa: ~30 min). revisar que la expectativa sea la intencion: HF y ADFT <1 meV, BN y BN-GGA >10 veces el experimental (26 +- 6 meV). si algun dia se calibra el funcional e+e-, la prueba debe cambiar a proposito.
4. tarea/adpt_fukui (1 commit, solo prueba, 7 s). prueba: adpt_malla_h. el +7 % de alfa(H) es malla (75x302 5.20; 99x590 4.84; 150x974 4.92; tesis 4.86); fukui f+ de O y N no depende de la malla.
5. tarea/md_mc y tarea/malla ya estan en master.

## abierto en pendientes (no tomado)
- opt multicomponente: falta el campo electrico estatico (el usuario lo deja en pendientes).
- ADPT: positron (deltaSCF contra ADPT) sin medir; causa del residuo de f+ de O y N sin encontrar; avisar o usar 99x590 en alfa de atomos y aniones (decision del usuario).
- positron: sin funcional e+e- util; ligadura de CH3Cl sin reproducir.
- md multicomponente: decisiones D1-D4 de modelo/md_multicomponente.md.
- scf_estabilidad agoto 900 s en pc1; pendiente de revisar.
- no tomo: paralelizacion, SCF_STAGNATION en la gui, mermin_reintento (landau).

## propuesta para PENDIENTES.md (landau decide al unir)
- ADPT protonico: HOMO coincide con deltaSCF (8.152 vs 8.151 eV con 2 protones; 18.598 vs 18.597 con 1); no se reproduce el 18 contra 7.8. abierto: LUMO (afinidad) 1.61 vs 0.98 eV y positron.
- alfa(H) +7 %: es la malla.
- BN/BN-GGA contra experimento: sobreligan 65 a 200 veces en CH3Cl.
- SCF C2/F2/O2: O2 certifica con el rescate, F2 converge, C2 certifica con Mermin y sin el queda el mejor intento (scf_mejor).

## nota de entorno
- pc2: binario en R13/R13/src/build-batch (rama actual tarea/adpt_fukui); AGAVE_BASIS=data/BASIS. no subir tests/baseline/__pycache__.
