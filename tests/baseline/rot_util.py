"""Rotaciones para las pruebas de vibraciones."""
import math
def rotz(R,atoms): return [(a,)+tuple(sum(R[i][j]*c[j] for j in range(3)) for i in range(3)) for a,*c in atoms]
def Rax(ax,th):
    n=math.sqrt(sum(t*t for t in ax)); x,y,z=[t/n for t in ax]; c,s=math.cos(th),math.sin(th)
    return [[c+x*x*(1-c),x*y*(1-c)-z*s,x*z*(1-c)+y*s],[y*x*(1-c)+z*s,c+y*y*(1-c),y*z*(1-c)-x*s],[z*x*(1-c)-y*s,z*y*(1-c)+x*s,c+z*z*(1-c)]]
