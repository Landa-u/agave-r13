# traspaso de pc2 a la otra cpu (2026-12-29)

pc2 deja de trabajar. la otra cpu retoma lo de abajo. todo lo hecho esta en ramas tarea/* ya subidas; nada toca master.

## ramas por unir (orden sugerido)
1. tarea/scan: SCF_STAGNATION (clave nueva) + limpieza del csv de intentos abandonados + prueba test_scf_estancamiento. toca tronco (SCF.*, RunArchive.*, JobManager.cpp, InputModel.cpp) y tests/baseline/load_keys.txt y test_input_roundtrip.py (obligatorio por la clave nueva). entregar solo.
2. tarea/malla: solo la nota de hallazgo; el codigo de la malla ya esta en master (9423f7b).
3. tarea/md_mc: tests/baseline/test_md_multicomponente.py (pasa) y modelo/md_multicomponente.md (borrador, sin aprobar). sin cambios de motor.
4. tarea/opt_mc: ya unida (f6c77d0).

## lo que retoma la otra cpu
- paralelizacion: la malla xc y el bucle de malla del gradiente ya van en paralelo (en master). queda en serie el ajuste de tres centros (FittingVector) y el fock de tres centros (TwoParticleMatrixDF). el cuello de botella real es el motor de integrales: Integrator::Interaction no escala mas alla de 2 hilos. medido con TwoParticleMatrixDF paralelizado por pares de capas (h2o + 1 proton, adft, dzvp): tiempo del bucle 1.54 s (1 hilo), 0.87 (2), 1.12 (3), 1.66 (4), 2.78 (6); la suma de tiempos por iteracion sube de 1.5 a 16 s. no es el asignador (MALLOC_ARENA_MAX, tcache, el new Shell de Interaction3), ni un candado (strace: sin futex), ni openmp (wait policy, schedule). sin causa. pista sin probar: trafico de cache o ancho de banda por los arreglos locales gigantes (oblk[MAXNCO^4]) que Interaction/Interaction3 tocan en cada llamada. el codigo paralelo de dos funciones se descarto sin commit; la receta esta en el hallazgo de la novedad de malla: FittingVector por capas auxiliares (cada hilo escribe sus elementos de cvec) y TwoParticleMatrixDF por pares de capas (cada par escribe su bloque de F); integradores por hilo con SetInteraction(&GammaCoulomb), creados antes de la region.
- mermin_reintento: detenido, queda para trabajar. falla igual sin ningun cambio de pc2: su premisa (el intento del usuario no certifica en 100 ciclos con MAX_CYCLES 100, oh 10 K) no se cumple en pc2, donde converge en ~44 ciclos. hay que decidir si la prueba depende de la maquina (blas, hilos) y que caso estable usar. no se toco la prueba. nota: con SCF_STAGNATION ahora hay un caso rapido y determinista del rescate (h4 con DIIS OFF y MIXING 1.0, test_scf_estancamiento.py).
- md multicomponente: el motor ya funciona (deriva de energia ~dt^2 con protones y con QUANTUM_HYDROGENS ALL). faltan 4 decisiones del usuario, listadas en modelo/md_multicomponente.md (que se mueve con un proton cuantico, positron, dof, cobertura). sin ellas no hay codigo.
- gui: SCF_STAGNATION no tiene fila en GuiCriteria.cpp todavia.
- sin validar: opt con hydrogen cuantico, mermin con protones en opt, roks, positron con hf; md con positron.

## notas de entorno de pc2
- AGAVE_BASIS ya es data/BASIS del repo.
- no subir tests/baseline/__pycache__.
- verificar.py tarda ~40 min con todo el mapa de SCF.*; se puede correr por --tests.
