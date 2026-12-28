"""Reference cluster of the dispersion gates and what deMon2k 6.3.5 prints for it without dispersion:
VWN/STO-3G/GEN-X2, closed shell CH3Cl + H2O + NH3, SCF to 1e-9, GRID FIXED FINE, QUADRATURE NORANDOM, OPTIMIZATION CARTESIAN MAX=1, PRINT OPT (run 2026-11-16)."""
import math
CLUSTER=[(6,0,0,0),(17,0,0,1.78),(1,1.03,0,-0.36),(1,-0.515,0.892,-0.36),(1,-0.515,-0.892,-0.36),(8,0.3,0.2,-3.2),(1,0.9,0.8,-3.7),(1,-0.5,0.6,-3.5),
         (7,3.1,0.4,0.9),(1,3.5,1.3,0.7),(1,3.7,-0.3,0.5),(1,3.2,0.3,1.9)]
WITHOUT=[(0.003950,-0.009867,0.018355),(-0.009603,0.003567,-0.012763),(-0.019360,-0.005246,0.002308),(0.007528,-0.015370,0.003240),(0.008419,0.007489,0.006742),(-0.041835,0.024404,-0.042789),
         (-0.030248,-0.034153,0.021164),(0.098630,-0.049102,0.028503),(0.054996,0.004329,0.030520),(-0.023960,-0.043396,0.018066),(-0.033298,0.030577,0.028333),(-0.002735,0.008738,-0.039321)]
def demon_printed(atoms,g):
    """What deMon2k prints under PRINT OPT (opt/trafo/projde1.f, bldtr.f): the plain Cartesian gradient with the span of
    sqrt(mass) x (translations, rotations about the centre of mass) removed.  That table has a net force even when the gradient has none."""
    MASS={1:1.00794,6:12.011,7:14.00674,8:15.9994,17:35.4527}   # STDMATOM of physcon.f
    n=len(atoms);m=[MASS[a[0]] for a in atoms];com=[sum(m[a]*atoms[a][k+1] for a in range(n))/sum(m) for k in range(3)]
    basis=[];flat=[v for r in g for v in r];out=flat[:]
    for k in range(3):
        for rotation in (False,True):
            v=[0.0]*(3*n)
            for a in range(n):
                s=math.sqrt(m[a]);p=[atoms[a][j+1]-com[j] for j in range(3)]
                if rotation: v[3*a+(k+1)%3]=-s*p[(k+2)%3];v[3*a+(k+2)%3]=s*p[(k+1)%3]
                else: v[3*a+k]=s
            for b in basis:
                d=sum(x*y for x,y in zip(v,b));v=[x-d*y for x,y in zip(v,b)]
            norm=math.sqrt(sum(x*x for x in v));basis.append([x/norm for x in v])
    for b in basis:
        d=sum(x*y for x,y in zip(flat,b));out=[x-d*y for x,y in zip(out,b)]
    return [out[3*a:3*a+3] for a in range(n)]
