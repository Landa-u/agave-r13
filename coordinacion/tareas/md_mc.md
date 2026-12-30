# tarea/md_mc
- equipo: pc2 (gibbs)
- estado: en curso, md multicomponente (protones, hidrogenos cuanticos, positron)
- archivos: tests/baseline/test_md_multicomponente.py (nuevo), modelo/md_multicomponente.md (borrador); motor sin cambios hasta aprobar el modelo
- no tocar: Agave.cpp, Win*, RTADFT
- hallazgo: el md actual ya corre con protones y con QUANTUM_HYDROGENS ALL; la energia conservada escala como dt^2
