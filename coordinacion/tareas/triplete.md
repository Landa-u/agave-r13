# tarea/triplete
- equipo: pc1
- estado: terminado 2026-12-30; falta unir a master
- archivos: ADFT.cpp/.h (solo conteo de puntos), RTADFT.cpp/.h, WinRT.cpp, GuiRtResults.h, i18n_es.tsv, pruebas tddft_triplete y rt_aviso
- objetivo: triplete h2 en x dentro de 2e-4 Eh sin tocar la cota; avisar si el impulso cambia de signo la densidad ajustada
- test_tddft_triplete no va en mapa_pruebas.csv: tarda mucho mas que el limite de 900 s; se corre a mano (AGAVE_MOLS=H2 o H2O)

## verificado (sobre 4a9436e)
- pasan: tddft_triplete (h2 y h2o, antes de traer master); 15 pruebas batch de ADFT/RTADFT; gui rt_guardado, rt_reinicio, criteria
- al unir: graphify update en src, recompilar y repetir rt_aviso y las de gui
