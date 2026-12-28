// stdin: ra rb; salida: E, va, vb, kaa, kab, kbb y las derivadas numericas de E y v
#include <CFunctional.h>
#include <Global.h>
#include <algorithm>
#include <cstdio>
int main()
{
  CFunctional c("VWN"); double a,b;
  while (scanf("%lf %lf",&a,&b)==2)
  {
    const double h=1e-5*std::max(a,b);
    printf("%.12e %.12e %.12e %.12e %.12e %.12e ",c.Energy(a,b),c.Potential(a,b,ALPHA),c.Potential(a,b,BETA),
           c.Kernel(a,b,ALPHA,ALPHA),c.Kernel(a,b,ALPHA,BETA),c.Kernel(a,b,BETA,BETA));
    printf("%.12e %.12e %.12e %.12e %.12e\n",(c.Energy(a+h,b)-c.Energy(a-h,b))/(2*h),(c.Energy(a,b+h)-c.Energy(a,b-h))/(2*h),
           (c.Potential(a+h,b,ALPHA)-c.Potential(a-h,b,ALPHA))/(2*h),(c.Potential(a,b+h,ALPHA)-c.Potential(a,b-h,ALPHA))/(2*h),
           (c.Potential(a,b+h,BETA)-c.Potential(a,b-h,BETA))/(2*h));
  }
  return 0;
}
