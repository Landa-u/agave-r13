# md multicomponente (borrador, pendiente de aprobacion)

Estado: el motor de MD ya corre con protones cuanticos y con QUANTUM_HYDROGENS ALL. Este documento fija el modelo que ya se ejecuta y lista lo que hay que decidir antes de tocar codigo.

## 1. ecuaciones
- E1 energia BO: E(R) = min sobre los orbitales de todas las especies (electrones, protones, hidrogenos, positron) del funcional NEO con cargas clasicas en R.
- E2 fuerza: F_A = -dE/dR_A (Hellmann-Feynman + Pulay + base auxiliar + malla). unidades: Eh/bohr.
- E3 verlet de velocidades: v(t+dt/2) = v(t) + F(t)/(2M) dt; x(t+dt) = x(t) + v(t+dt/2) dt; v(t+dt) = v(t+dt/2) + F(t+dt)/(2M) dt.
- E4 temperatura: K = 1/2 sum_A M_A v_A^2; T = 2K / (dof k_B); dof = 3N - 6 (3N - 5 lineal), N = centros clasicos.
- E5 conservada: H = K + E(R) (+ calor del bano si hay termostato).
- E6 error: max |H(t) - H(0)| ~ dt^2.

## 2. algoritmo
1. leer centros, masas M_A y velocidades (aleatorias o dadas). 2. SCF multicomponente en R(0) y fuerzas (E2). 3. por paso: E3, SCF reusando la matriz de Fock de todas las especies (warm start), fuerzas, termostato, registrar K, E, H, T.

## 3. mapa al codigo
- E1, E2: QMEngine::Solve y Evaluate (Engine.cpp), Gradient (validado en test_gradient_multicomponent).
- E3, E4, E5: MD::Step y MD::Temperature (MD.cpp); RunMD (MDRun.cpp) lee masas de ELEMENT_MASS por atomo.
- warm start: Engine.cpp, copia F de cada especie y spin.

## 4. entradas y salidas
- entra: el mismo input del SCF multicomponente mas MD_* (steps, timestep, thermostat, temperature, seed, restart).
- sale: _md_steps.csv (conserved_Eh, temperature_K, ...), _md_trajectory.xyz, _md_restart.txt, estadisticas.

## 5. hilo
Solo batch. La hoja de MD en la GUI debe correr en su propio hilo con avance y «Detener» (regla de hilos): fuera de este alcance.

## 6. validacion
tests/baseline/test_md_multicomponente.py: deriva de H y su razon al doblar dt (esperada 4, ventana 3.3-4.7).
- OH + proton ADFT: 2.7e-6 Eh (dt 0.2 fs), 1.1e-5 (0.4 fs), razon 4.06.
- idem con Nose-Hoover; agua HF con hidrogenos cuanticos: 1.0e-6 y 4.2e-6, razon 3.99.

## 7. archivos
MD.*, MDRun.*, Engine.* (sin cambios propuestos todavia); prueba nueva.

## decisiones abiertas (necesitan tu respuesta)
- D1 que se mueve: hoy el centro de expansion de cada proton/hidrogeno cuantico se trata como particula clasica con masa de ELEMENT_MASS[H] (1.00794 u, incluye el electron). La energia no es variacional respecto al centro, asi que su dinamica es ficticia aunque H se conserve. Opciones: (A) dejarlo asi; (B) fijar los centros cuanticos y mover solo los atomos pesados; (C) usar la masa del proton (1.007276 u); (D) un esquema distinto (Ehrenfest nuclear-electronico).
- D2 positron: a que atomo se ancla su base y que masa se le da; hoy no hay prueba de MD con positron.
- D3 dof: contar solo los centros clasicos (hoy) o tambien las particulas cuanticas.
- D4 cobertura: cuales esquemas se validan para MD (adft protones, hf hidrogeno, mermin, positron) y la hoja de la GUI.
