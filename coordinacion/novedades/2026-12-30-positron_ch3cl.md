# positron_ch3cl: ligadura del positron en ch3cl contra experimento

- experimental: 26 +- 6 meV (swann y gribakin, medidas de danielson y surko).
- medido (dzvp, positron casi vacio, et-diffuse, 13+13 electrones, certificado todo): hf -0.06 meV (sin estado ligado), adft sin correlacion 0.19 meV, epc bn 5113 meV, epc bn-gga 1448 meV. con tzvp igual: hf sin ligadura, bn 5291, bn-gga 1678.
- sin polarizacion no hay ligadura (dipolo ~2 d, apenas sobre el critico 1.625 d). bn sobreliga unas 200 veces y bn-gga unas 65; el propio programa avisa que bn es experimental y sobreliga. son los dos unicos funcionales e+e- del codigo.
- conclusion: hoy agave no reproduce la ligadura de moleculas polares pequenas; hace falta un funcional e+e- calibrado o correlacion de muchos cuerpos.
- prueba nueva test_positron_ch3cl.py: hf y adft < 1 meV; bn y bn-gga > 10 veces el experimental. no fija ningun valor de ligadura. pasa (29 min, 4 corridas en paralelo con 1 hilo).
- no va en mapa_pruebas.csv: pasa del limite de 900 s; se corre a mano.
- ojo: una primera corrida mia usaba 9+9 electrones (ch3cl tiene 26); descartada, la molecula salia cargada.
- no cambia el codigo.
