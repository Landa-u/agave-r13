#include <cmath>
#include <strings.h>
#include <EPCFunctional.h>

EPCResult EPCFunctional::EPC17_2(double rho_e,double rho_p)
{
  EPCResult r;
  const double threshold=1.0e-10;
  if (!(rho_e>=threshold) || !(rho_p>=threshold) ||
      !std::isfinite(rho_e) || !std::isfinite(rho_p)) return r;

  const double a=2.35;
  const double b=2.4;
  const double c=6.6;
  const double root=std::sqrt(rho_e*rho_p);
  const double factor=a-b*root+c*rho_e*rho_p;
  if (!(factor>0.0) || !std::isfinite(factor)) return r;
  const double f2=factor*factor;
  r.energy_density=-rho_e*rho_p/factor;
  r.proton_potential=(-a*rho_e+0.5*b*std::sqrt(rho_p)*std::pow(rho_e,1.5))/f2;
  r.electron_potential=(-a*rho_p+0.5*b*std::sqrt(rho_e)*std::pow(rho_p,1.5))/f2;
  return r;
}

void EPCFunctional::Kernel17_2(double rho_e,double rho_p,double &ee,double &ep,double &pp)
{
  ee=ep=pp=0.0;
  const double threshold=1.0e-10;
  if (!(rho_e>=threshold) || !(rho_p>=threshold) ||
      !std::isfinite(rho_e) || !std::isfinite(rho_p)) return;
  const double a=2.35,b=2.4,c=6.6;
  const double u=rho_e,v=rho_p;
  const double su=std::sqrt(u),sv=std::sqrt(v);
  const double f=a-b*su*sv+c*u*v;
  if (!(f>0.0) || !std::isfinite(f)) return;
  const double f2=f*f,f3=f2*f;
  const double fu=-0.5*b*sv/su+c*v;
  const double fv=-0.5*b*su/sv+c*u;
  const double ne=-a*v+0.5*b*su*v*sv;
  const double np=-a*u+0.5*b*sv*u*su;
  ee=0.25*b*v*sv/su/f2-2.0*ne*fu/f3;
  pp=0.25*b*u*su/sv/f2-2.0*np*fv/f3;
  ep=(-a+0.75*b*su*sv)/f2-2.0*ne*fv/f3;
}

// eps(rs) de Boronski-Nieminen en Ry con sus dos primeras derivadas en rs
static void BNEps(double rs,double &e,double &d1,double &d2)
{
  if (rs<=0.302)
  {
    const double a=-1.56,b=0.051,c=-0.081,d=1.14,L=std::log(rs);
    e=a/std::sqrt(rs)+(b*L+c)*L+d;
    d1=-0.5*a*std::pow(rs,-1.5)+(2.0*b*L+c)/rs;
    d2=0.75*a*std::pow(rs,-2.5)+(2.0*b-2.0*b*L-c)/(rs*rs);
  }
  else if (rs<=0.56)
  {
    const double a=-0.92305,b=-0.05459;
    e=a+b/(rs*rs); d1=-2.0*b/(rs*rs*rs); d2=6.0*b/std::pow(rs,4);
  }
  else if (rs<=8.0)
  {
    const double A=-13.15111,s=2.5,B=2.8655,C=-0.6298,r=rs+s;
    e=A/(r*r)+B/r+C; d1=-2.0*A/(r*r*r)-B/(r*r); d2=6.0*A/std::pow(r,4)+2.0*B/(r*r*r);
  }
  else
  {
    const double A=-10250.5786,B=44.50466,C=-0.524;
    e=A/std::pow(rs,6)+B/(rs*rs*rs)+C; d1=-6.0*A/std::pow(rs,7)-3.0*B/std::pow(rs,4);
    d2=42.0*A/std::pow(rs,8)+12.0*B/std::pow(rs,5);
  }
}

// derivadas respecto a la densidad n del gas de electrones, en Hartree
static bool BNEpsDensity(double n,double &e,double &en,double &enn)
{
  if (!(n>=1.0e-12) || !std::isfinite(n)) return false;
  const double rs=std::pow(3.0/(4.0*3.14159265358979323846*n),1.0/3.0);
  double a,b,c; BNEps(rs,a,b,c);
  const double rsn=-rs/(3.0*n),rsnn=4.0*rs/(9.0*n*n);
  e=0.5*a; en=0.5*b*rsn; enn=0.5*(c*rsn*rsn+b*rsnn);
  return true;
}

// h=eps(n) exp(-alpha e/3), e=g/(n q)^2, g=|grad n|^2, q^2=4 kF/pi
bool EPCFunctional::BNGradient(double n,double g,double alpha,BNTerms &h)
{
  double e,en,enn;
  h=BNTerms();
  if (n<1.0e-12 && alpha==0.0) { h.h=-0.262; return true; }   // limite n->0 del ajuste
  if (!BNEpsDensity(n,e,en,enn)) return false;
  const double pi=3.14159265358979323846;
  const double q2=4.0*std::pow(3.0*pi*pi*n,1.0/3.0)/pi;
  const double t=alpha/(3.0*n*n*q2),u=t*g,F=std::exp(-u);
  if (!(F>0.0)) return false;
  const double un=-7.0*u/(3.0*n),unn=70.0*u/(9.0*n*n),ung=-7.0*t/(3.0*n);
  h.h=e*F;
  h.n=F*(en-e*un);
  h.g=-F*e*t;
  h.nn=F*(enn-2.0*en*un-e*unn+e*un*un);
  h.ng=F*(-en*t-e*ung+e*un*t);
  h.gg=F*e*t*t;
  return true;
}

// lineal en rho_pos: el ajuste auxiliar puede darla negativa
EPCResult EPCFunctional::BNPositron(double rho_e,double rho_pos,double g,double alpha)
{
  EPCResult r;
  BNTerms h;
  if (!std::isfinite(rho_pos) || !BNGradient(rho_e,g,alpha,h)) return r;
  r.energy_density=rho_pos*h.h;
  r.electron_potential=rho_pos*h.n;
  r.electron_gradient=2.0*rho_pos*h.g;
  r.proton_potential=h.h;      // potencial del positron (campo reutilizado de EPCResult)
  return r;
}

EPCResult EPCFunctional::Pair(int kind,double rho_e,double rho_x,double g)
{
  return kind>=2 ? BNPositron(rho_e,rho_x,g,kind==3 ? BN_ALPHA : 0.0) : EPC17_2(rho_e,rho_x);
}

std::string EPCFunctional::Warning(const char *name)
{
  const bool gga=strcasecmp(name,"BN-GGA")==0;
  if (!gga && strcasecmp(name,"BN")!=0 && strcasecmp(name,"EPC-BN")!=0) return "";
  std::string w="EPC "+std::string(name)+" is EXPERIMENTAL for molecules: it overbinds the positron. ";
  if (gga) w+="Reference (Hofierka 2022): LiH about 3 times, H2CO about 30 times too bound. "
              "alpha=0.22 comes from the Arponen-Pajanne LDA; its use with BN is an extrapolation.";
  else w+="Its correlation potential does not vanish at zero electron density (-0.262 Eh), "
          "so the binding energy is not physical (LiH 7.1 eV, reference 1.06 eV).";
  return w;
}
