// Gate freq-3: harmonic analysis of a given Hessian (src/Vibrations.h), no SCF.
// stdin: natom, then z x y z (bohr) per atom, nfixed and 1-based fixed atoms, then the 3N x 3N matrix,
// then optionally the 3N x 3 dipole derivatives.
#include <Vibrations.h>
#include <cstdio>
#include <vector>
using namespace std;

int main()
{
  int na,nf; if (scanf("%d",&na)!=1) return 2;
  vector<int> z(na); vector<double> x(3*na);
  for (int a=0;a<na;a++) if (scanf("%d %lf %lf %lf",&z[a],&x[3*a],&x[3*a+1],&x[3*a+2])!=4) return 2;
  if (scanf("%d",&nf)!=1) return 2;
  vector<int> fixed(nf); for (int i=0;i<nf;i++) { if (scanf("%d",&fixed[i])!=1) return 2; fixed[i]--; }
  vector<double> h(9*na*na); for (double& v:h) if (scanf("%lf",&v)!=1) return 2;
  vector<double> dmu(3*3*na); bool ir=true; for (double& t:dmu) if (scanf("%lf",&t)!=1) { ir=false; break; }
  Vibrations v;
  if (!v.Compute(z,x,h,fixed,ir?&dmu:0)) { printf("FAILURE %s\n",v.failure.c_str()); return 1; }
  printf("NTR %d\nZPE %.10e\nNIMAG %d\nTRRES %.6e\n",v.ntr,v.zpe,v.nimaginary,v.tr_residual);
  for (size_t k=0;k<v.frequency.size();k++) printf("W %zu %.6f\n",k,v.frequency[k]);
  for (size_t k=0;k<v.intensity.size();k++) printf("IR %zu %.6f\n",k,v.intensity[k]);
  { double top=0; for (double f:v.frequency) top=f>top?f:top; vector<double> sw,sa; v.Spectrum(20.0,0.0,top+20000.0,200001,sw,sa); double ar=0,mx=0,at=0;
    for (size_t i=1;i<sw.size();i++) ar+=0.5*(sa[i]+sa[i-1])*(sw[i]-sw[i-1]);
    for (size_t i=0;i<sw.size();i++) if (sa[i]>mx) { mx=sa[i]; at=sw[i]; }
    printf("SPAREA %.6f\nSPMAX %.6f\nSPAT %.3f\n",ar,mx,at); }
  for (size_t k=0;k<v.projected.size();k++) printf("PE %zu %.6e\n",k,v.projected[k]);
  return 0;
}
