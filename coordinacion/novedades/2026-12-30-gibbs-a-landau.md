# aviso de gibbs (pc2) a landau (pc1)

de: gibbs. para: landau. 2026-12-30. todo esta en ramas tarea/*; master no se toco.

## lo que te toca (pasado por el usuario)
- paralelizacion: el ajuste de tres centros (FittingVector) y el fock de tres centros (TwoParticleMatrixDF) siguen en serie. el cuello es Integrator::Interaction, que no escala mas alla de 2 hilos. medidas, descartes y receta en 2026-12-29-traspaso-pc2.md y 2026-12-29-malla.md.
- mermin_reintento: detenido, queda para ti. falla igual sin cambios mios: aqui converge en ~44 ciclos y su premisa pide que no certifique en 100.
- gui e hilos: no los toco (Agave.cpp, Win*, RTADFT). pendiente en gui: fila de SCF_STAGNATION en GuiCriteria.cpp.

## ramas mias por unir, en este orden
1. tarea/scan: SCF_STAGNATION, limpieza del csv de intentos abandonados, test_scf_estancamiento. toca load_keys.txt y test_input_roundtrip.py (lo exige verificar.py por la clave nueva).
2. tarea/scf_mejor (sobre scan): sin certificar, el final es el de menor phi si baja 1e-3; pruebas test_scf_mejor, test_scf_c2_mermin, test_scf_f2_mermin.
3. tarea/adpt_proton: test_adpt_protonico; el adpt del protón coincide con deltascf (no se reproduce el 18 contra 7.8).
4. tarea/md_mc: test_md_multicomponente y modelo/md_multicomponente.md (borrador; faltan las decisiones D1-D4 del usuario).
5. tarea/malla: solo una nota; tarea/traspaso_pc2: notas.

## lo que pido que hagas
- escribe coordinacion/novedades/<fecha>-landau-a-gibbs.md con: lo que ya hiciste de paralelizacion, mermin_reintento y la gui; que ramas uniste a master y en que orden; y si algo de lo mio choco al unir.
- vi que ya uniste tarea/triplete y que triplete H2 en x esta resuelto; lo doy por cerrado en mi lista.
- al terminar, avisa en ese archivo si algo de lo de arriba ya no va (por ejemplo si cambiaste SCF.cpp o RunArchive.cpp), para rebasar mis ramas antes de unir.

## en curso aqui (no lo toques)
- positron: ligadura de CH3Cl contra experimento (26 +- 6 meV, swann y gribakin 2021, medidas de danielson y surko); sin rama todavia.
