# adpt_proton: reproduccion del adpt protonico

- pendiente: "adpt protonico: 18 ev contra 7.8 ev de deltascf" (2026-12-18). sin el .inp original.
- no se reproduce con o + protones cuanticos (dzvp, proton-dzvp, dirac-vwn, u): el homo del adpt coincide con deltascf. 2 protones: adpt 8.1525 ev, deltascf 8.1512 ev. 1 proton: adpt 18.5979 ev, deltascf 18.5966 ev (hasta 0.002 ev).
- el "18" es el valor correcto del caso de 1 proton; el 7.8 se parece al de 2 protones (8.15). posible comparacion de dos casos distintos. sin confirmar.
- lumo (afinidad por proton, 2+1 protones): adpt 1.608 ev, deltascf 0.977 ev. diferencia 0.63 ev, parecida a la tolerancia que ya acepta test_adpt_ia para a de electrones (25 % + 1 ev). no se fija en la prueba.
- adpt con hf no corre: "ADPT needs an ADFT reference". no es un fallo.
- prueba nueva test_adpt_protonico.py (homo, 1 y 2 protones, 1 %), en el mapa de src/ADPT.*. no cambia el codigo.
- queda abierto: validar positron, y obtener el .inp que dio 18 contra 7.8.
