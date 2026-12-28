#!/usr/bin/env python3
"""Genera data/POSITRON_BASIS/ET_AGAVE: exponentes z0*b^k, k=0..n-1, sin contraer.
Uso: bases_positron.py > data/POSITRON_BASIS/ET_AGAVE"""
# nombre: descripcion, [(l,z0,b,n)]
BASES={
 'ET-STANDARD':('8s7p4d; generacion propia, no publicada; ligaduras de unos 30 meV o mas',[(0,1e-3,3,8),(1,1e-3,3,7),(2,1e-2,3,4)]),
 'ET-DIFFUSE':('12s11p5d; generacion propia, no publicada; ligaduras debiles',[(0,1e-5,3,12),(1,1e-5,3,11),(2,1e-3,3,5)]),
 'ET-10S9P8D7F3G':('publicada: arxiv 2605.06926, metodos; costosa',[(0,1e-3,2.2,10),(1,1e-3,2.2,9),(2,1e-2,2.2,8),(3,1e-2,2.2,7),(4,1e-1,2.2,3)]),
}
for name,(text,spec) in BASES.items():
    print(f'O-POSITRON {name}\n# {text}\n{sum(n for *_,n in spec)}')
    for l,z,b,n in spec:
        for k in range(n): print(f'{l+1} {l} 1\n{z*b**k:.10E} 1.0')
    print()
