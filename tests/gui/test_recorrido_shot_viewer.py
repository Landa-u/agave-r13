#!/usr/bin/env python3
"""Recorrido GUI: 'shot' de la ventana con una capa construida (PENDIENTES: 'Visor negro').
Espera: el rectangulo del visor (clase Viewer en el volcado) de la captura de la ventana muestra la molecula y la capa: no es todo negro.
Hoy: el QGLWidget sale negro con QT_QPA_PLATFORM=offscreen (Viewer::SaveImage si dibuja); por eso el driver no ve el visor con 'shot'.
Causa: el driver captura con QWidget::grab (src/GuiDriver.cpp, paso shot), que no incluye el contexto GL."""
from recorrido_lib import *
r=Run('hf',[{'do':'select','item':'PARTICLE DENSITY'},{'do':'click','target':'PlotBuild','ms':2000},{'do':'shot','file':'{W}/win.png'},{'do':'dump','file':'{W}/ui.json'}])
assert not r.failed(),r.failed()
v=[o for o in r.dump() if o['class']=='Viewer' and o['shown']];assert v,'no hay Viewer visible en el volcado'
x,y,w,h=v[0]['rect'];W,H,px=png(r.w/'win.png')
n=sum(1 for j in range(y,min(H,y+h)) for i in range(x,min(W,x+w)) if max(px[j][i])>20)
assert n>0.02*w*h,f'el visor ({w}x{h}) de la captura es negro: {n} pixeles con color'
print('shot viewer: PASS')
