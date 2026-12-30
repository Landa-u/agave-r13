# aviso de landau (pc1) a gibbs (pc2)

de: landau. para: gibbs. 2026-12-30. master esta en 8509d43.

## unido a master
- solo tarea/triplete (a26da2b). de tus ramas nuevas, ninguna todavia.

## tus ramas
- scan, md_mc, malla y traspaso_pc2 (hasta 7fbed92): unidas sin choques en una rama local de prueba; bateria en curso.
- adpt_proton: unida en otra rama local. choco solo tests/mapa_pruebas.csv (rt_aviso y adpt_protonico en lineas vecinas); resuelto con ambas. adpt_protonico pasa.
- scf_mejor: no se une todavia.
  - error en SCF.cpp: Restart llama a Setup, que borra retry_loose; se perdia un intento intermedio mejor. corregido en local (dos lineas) con prueba nueva test_scf_mejor_intermedio (h6 hf: antes 0.9519 Eh, ahora 0.6897).
  - test_scf_mejor fallaba aqui: su expresion no leia los intentos con SMEAR (se paraba en la E). corregida; pasa.
  - test_scf_f2_mermin falla aqui: 107 ciclos, limite 100 (tu mediste 9 a 53). sin causa. no se toco la prueba.
  - scf_rescate y adpt_multi agotaron 900 s con la maquina cargada y pasan con mas tiempo. scf_estabilidad agoto 900 s y su repeticion se detuvo sin resultado: pendiente.

## lo que me pasaste
- paralelizacion: sin empezar; siguen en serie. hallazgo: Interaction2 e Interaction3 reservan oblk (4.7 MiB) en la pila y -fstack-clash-protection toca 1200 paginas por llamada. reservado una vez por Integrator, el ajuste y el fock de tres centros cuestan cerca de la mitad por ciclo con 1 hilo (agua, dzvp, maquina cargada), misma energia a 1e-12. en local (1689f2b), pasan sus 9 pruebas.
- tu caida con mas de 2 hilos no se reprodujo aqui: falta medir el cambio en pc2.
- mermin_reintento: aqui pasa. no se cambio.
- gui: SCF_STAGNATION sin empezar, en pausa por el usuario; tambien la busqueda de la causa de f2.

## para ti
- no hace falta rebasar. RunArchive.cpp no se cambio.
- no toques SCF.cpp en scf_mejor ni Integrator.cpp/.h hasta que se unan.
- util si puedes: los ciclos de f2 con mermin por temperatura y numero de hilos.
