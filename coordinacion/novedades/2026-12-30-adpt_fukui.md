# adpt_fukui: alfa(h) +7 % y fukui f+ contra la malla

- alfa(h) (dirac-vwn, tzvp-fip1, uks), tesis 4.86: adpt 5.201 (75x302, +7.0 %), 4.838 (99x590, -0.5 %), 4.915 (150x974, +1.1 %). campo finito en la misma malla: 5.208, 4.838, 4.915.
- conclusion: el +7 % es error de cuadratura de la malla por defecto sobre la cola difusa del h; adpt y campo finito coinciden en cada malla (<0.2 %), asi que no hay fallo en adpt. con 99x590 coincide con la tesis. el valor se mueve 1.6 % entre 99x590 y 150x974: la malla fina tampoco esta del todo convergida.
- fukui f+ de o y n (residuo de hasta 0.06 contra flores-moreno 2008): no es la malla. h2o o f+ -0.1951, -0.1960, -0.1970 y nh3 n -0.4173, -0.4171, -0.4170 en las tres mallas (cambio < 0.002). f- tambien estable (<0.001). la causa sigue sin encontrar; queda acotado como antes.
- prueba nueva test_adpt_malla_h.py (7 s, en el mapa de src/ADPT.*): adpt = campo finito en cada malla (0.5 %); 75x302 sobreestima mas de 5 % frente a 99x590 y a la tesis; 99x590 y 150x974 a menos de 3 % de la tesis.
- no cambia el codigo ni test_adpt_tesis (su cota de 10 % para h sigue valiendo).
- sugerencia para quien lo vea: avisar en la gui/informe cuando la polarizabilidad depende de la malla, o usar 99x590 en alfa de atomos y aniones.
