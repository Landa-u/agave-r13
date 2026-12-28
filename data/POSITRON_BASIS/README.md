# Bases de positrón

`ET_AGAVE` (formato D2K, etiqueta `O-POSITRON NOMBRE`). El mismo juego va en todos los átomos, sin contraer. Se genera con `tools/bases_positron.py`.

Uso: `BASIS POSITRON ET-STANDARD` en el `.inp`, o el menú de base de la pestaña POSITRON. No hay que configurar nada: AGAVE busca primero en `BASIS` y, si el nombre no está, en `data/POSITRON_BASIS/ET_AGAVE` junto al ejecutable. `AGAVE_POSITRON_BASIS` permite otro archivo.

Regla: ζ_k = ζ₀ β^k, k = 0…n−1, para cada l.

| Base | s | p | d | f | g | β | Origen |
|---|---|---|---|---|---|---|---|
| `ET-STANDARD` | 8, 1e-3 | 7, 1e-3 | 4, 1e-2 | – | – | 3.0 | propia, no publicada |
| `ET-DIFFUSE` | 12, 1e-5 | 11, 1e-5 | 5, 1e-3 | – | – | 3.0 | propia, no publicada |
| `ET-10S9P8D7F3G` | 10, 1e-3 | 9, 1e-3 | 8, 1e-2 | 7, 1e-2 | 3, 1e-1 | 2.2 | publicada, arXiv:2605.06926 (métodos) |

Cada celda: número de funciones, ζ₀ en bohr⁻². La forma y los intervalos (ζ₀ de 1e-4 a 1e-3 en s y p, de 1e-3 a 1e-2 en d y f; β de 2.2 a 3.0) son los de Hofierka 2022 (arXiv:2105.06959, métodos); `ET-DIFFUSE` baja s y p a 1e-5, fuera de ese intervalo. En los artículos la base even-tempered va en un solo centro, junto con aug-cc-pVXZ en los núcleos y centros fantasma; aquí va sola y en todos los átomos.

Elección: el menor exponente debe cumplir ζ₀ ≤ 2ε_b (misma fuente). Con 1e-3 se cubren ligaduras desde 13.6 meV; con 1e-5, desde 0.14 meV.

## Convergencia medida

Hartree-Fock, blanco congelado (`GAS POSITRON ALPHA 0.000001`), ligadura = −ε del positrón en meV; todas certificadas.

| Molécula, base electrónica | Base de positrón | Ligadura | Nulos | Hofierka 2022 (HF) |
|---|---|---|---|---|
| LiH, aug-cc-pVDZ | `E+S` | −8.24 | 0 | 130 |
| | `ET-STANDARD` | 128.97 | 1 | 130 |
| | `ET-DIFFUSE` sin d | 128.87 | 5 | 130 |
| | `ET-DIFFUSE` | 128.92 | 6 | 130 |
| | `ET-10S9P8D7F3G` | 129.02 | 14 | 130 |
| LiH, aug-cc-pVTZ | `ET-STANDARD` | 129.36 | 1 | 130 |
| H₂CO, aug-cc-pVDZ | `E+S` | −364.65 | 0 | 0.3 |
| | `ET-STANDARD` | −11.66 | 9 | 0.3 |
| | `ET-DIFFUSE` sin d | 0.32 | 27 | 0.3 |
| | `ET-DIFFUSE` | 0.33 | 31 | 0.3 |

LiH a 1.606 Å; H₂CO con CO 1.178 Å, CH 1.093 Å, HCH 116.1°. Un valor negativo quiere decir que la base no liga.

"Nulos": combinaciones casi dependientes que se quitan (autovalor de S menor que 1e-8). El corte no se ajustó.

## E+S, E+A y E+B

Las tres de `BASIS` son idénticas entre sí y a `PSX-TZ` (6s4p3d2f, ζ mínimo 0.0171). Solo cubren ligaduras por encima de 232 meV: LiH y H₂CO salen sin ligar. AGAVE avisa si el menor exponente pasa de 0.01.
