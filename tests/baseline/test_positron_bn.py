#!/usr/bin/env python3
"""LiH + e+ con EPC BN / BN-GGA (experimentales): ajuste publicado y diferencias finitas."""
import shutil,subprocess
from positron_util import EXE,KS,ROOT,WORK,build,run
CPP=r'''#include <initializer_list>
#include <cmath>
#include <cstdio>
#include <EPCFunctional.h>
int main(){ double w=0;
 for(double al:{0.0,BN_ALPHA}) for(double n:{30.0,3.0,0.3,0.02,1e-3,3e-5}) for(double s:{0.3,2.0,8.0}){
  double g=s*s*n*n,d=1e-6*n,e=1e-6*g; BNTerms a,b,c,p,q;
  EPCFunctional::BNGradient(n,g,al,a);
  EPCFunctional::BNGradient(n+d,g,al,b);EPCFunctional::BNGradient(n-d,g,al,c);
  EPCFunctional::BNGradient(n,g+e,al,p);EPCFunctional::BNGradient(n,g-e,al,q);
  double r[5]={((b.h-c.h)/(2*d)-a.n)*n,((p.h-q.h)/(2*e)-a.g)*g,((b.n-c.n)/(2*d)-a.nn)*n*n,
               ((p.n-q.n)/(2*e)-a.ng)*g*n,((p.g-q.g)/(2*e)-a.gg)*g*g};
  for(double x:r) w=std::fmax(w,std::fabs(x/a.h)); }
 printf("%.3e\n",w);
 for(double al:{0.0,BN_ALPHA}) for(double n:{30.0,2.0,0.02,0.0003})
  printf("%.12f\n",EPCFunctional::BNPositron(n,1.0,4*n*n,al).energy_density); }
'''
# calculado aparte con el ajuste publicado (prb 34, 3820), alpha=0.22, |grad n|=2n y q2=4kF/pi
BN_REF=[-1.044221973919,-0.574113880785,-0.302641745464,-0.242130427456,
        -1.019493184753,-0.541163474171,-0.230028283507,-0.079603020035]
try:
    (WORK/'fd.cpp').write_text(CPP)
    subprocess.run(['g++','-std=c++11',f'-I{ROOT}/src',str(WORK/'fd.cpp'),str(ROOT/'src/EPCFunctional.cpp'),'-o',str(WORK/'fd')],check=True)
    w,*h=[float(x) for x in subprocess.run([str(WORK/'fd')],capture_output=True,text=True).stdout.split()]
    print(f'derivadas de BN/BN-GGA contra FD: error relativo {w:.1e}',flush=True); assert w<1e-4
    d=max(abs(a-b) for a,b in zip(h,BN_REF))
    print(f'BN y BN-GGA contra valores calculados aparte: {d:.1e} Eh',flush=True); assert len(h)==8 and d<1e-8   # las constantes de rs>8 estan redondeadas a 7 cifras
    # dE/dN del positron contra su valor orbital: energia y potenciales de las dos especies
    for f,h in (('BN',0.05),('BN-GGA',0.005)):
        b=f'AUX_BASIS GENERATED\nGRID 75x302\nSCF Dirac-VWN\nTOLERANCE 1e-9\nRESIDUAL_TOLERANCE 1e-7\nEPC {f}\n'
        c=0.5 if f=='BN' else 0.025
        lo,mid,hi=(run(f'{f}{k}','DZV',b,c+k*h) for k in (-1,0,1))
        for x in ('_summary.txt','.scf.tex','.out'): assert 'EXPERIMENTAL' in (WORK/f'{f}0'/f'res{x}').read_text(),x
        fd=(hi[0]-lo[0])/(2*h)
        print(f'{f}: dE/dN={fd:.6f} eps={mid[1]:.6f} dif={fd-mid[1]:+.1e} Eh',flush=True); assert abs(fd-mid[1])<1e-4
    # nucleo de ADPT contra la derivada del potencial, por bloques de especie
    kernel=build('kernel_fd')
    for f in ('BN','BN-GGA'):
        k=run('k'+f,'DZV',f'AUX_BASIS GENERATED\nGRID 75x302\nSCF Dirac-VWN\nEPC {f}\n',0.025,kernel)
        print(f'{f} nucleo contra FD:',' '.join(f"{''.join(b)}={v:.1e}" for b,v in k),flush=True)
        assert len(k)==4 and all(v<1e-3 for b,v in k)
    print('PASS')
finally: shutil.rmtree(WORK,ignore_errors=True)
