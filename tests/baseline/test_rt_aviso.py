#!/usr/bin/env python3
"""Aviso de RT-ADFT: H2 en x, DZVP, 75x302. Con kappa 1e-3 el impulso cambia de signo la densidad ajustada y avisa; con 1e-5 no."""
import sys;sys.path.insert(0,__import__('os').path.dirname(__file__))
import re
import tempfile
from pathlib import Path
import adpt_util as u
H2='2\n\nH 0 0 0.37\nH 0 0 -0.37\n'; DT=4/24.188843265857
with tempfile.TemporaryDirectory(prefix='agave-rt-aviso-') as W:
    for k in (1e-3,1e-5):
        _,out=u.run(f'k{k}',H2,'DZVP','Dirac-VWN','R',1,1,W,adpt=f'RTADFT ON\nRT_STEPS 6\nRT_TIMESTEP_AS 4\nRT_FIELD KICK {k/DT} 0 0\nRT_FOCK_TOLERANCE 1e-9\nRT_ENERGY_TOLERANCE 1e-9\n')
        assert 'RT-ADFT STATUS: COMPLETED' in out,out[-800:]
        rep=(Path(W)/f'k{k}'/'res_rtadft_method.txt').read_text()
        n=[re.findall(r'WARNING: the kick changes .* at (\d+) or more grid points',x) for x in (out,rep)]
        print('kappa',k,'puntos (salida, informe):',n)
        assert n[0]==n[1] and len(n[0])==(k==1e-3),n
print('RT-ADFT aviso: PASS')
