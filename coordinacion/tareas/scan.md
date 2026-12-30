# tarea/scan
- equipo: pc2 (gibbs)
- estado: en curso, verificando el scan 3x2 lento
- archivos: RelaxedScan.*, OPT.* (solo lo necesario); no tocar Agave.cpp, Win*, RTADFT
- objetivo: scan 3x2 termina; opt.certification.csv pequeño; punto 6 en _opt_trajectory.xyz

## verificado (2026-12-29)
- repro: agua STO-3G, ADFT Dirac-VWN, SCAN_DISTANCE 1 2 1.7 1.9 3 + SCAN_ANGLE 2 1 3 100 110 2, opt por defecto: 513 s, 38 ciclos, csv 32 MB.
- ciclos normales 3.4 s; en el punto 6 (ciclos 2-4) el primer scf agota 500 iteraciones sin certificar (107 s, 76000 filas) y el reintento converge en ~17.
- save() cuesta 7 s de 513: no es la causa. el punto 6 falta si el run se corta antes de terminarlo.
- causa: SCF.cpp Retry(): el intento con opciones del usuario corre hasta max_cycles antes del rescate.
