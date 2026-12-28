# Salidas de referencia

Estas tablas y resúmenes se generaron con el ejecutable batch validado el 2026-10-05. Son evidencia de regresión para bases mínimas, no benchmarks de precisión científica.

- `h2_r/`: conjunto completo de las diez salidas MP2.
- `proton_r/`, `proton_u/`, `proton_frozen/`: resúmenes y diagnósticos representativos.
- `hydrogen_pb4/`, `hydrogen_pb5/`: resúmenes y contribuciones por bloques distinguibles.

PB4-D/PB5-D requieren una biblioteca `PB45_AGAVE` externa, que no se copia en este repositorio. Los reports conservan el `Output base` absoluto del entorno de validación para que la procedencia no se confunda con una ejecución del usuario.
