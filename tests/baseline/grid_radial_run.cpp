// radio maximo de la malla de cada atomo tras PrepareGrid; stdin: Z...
#include <Atom.h>
#include <DFT.h>
#include <Structure.h>
#include <System.h>
#include <cmath>
#include <cstdio>
struct G:DFT
{
  G(System* s):DFT(s){}
  double Rmax(int ia)
  {
    PrepareGrid(ia,false);
    double m=0.0;
    for (int i=0;i<ngp;i++)
      m=std::max(m,std::sqrt(std::pow(gx[i]-sys->mol->atom[ia]->x,2)+std::pow(gy[i]-sys->mol->atom[ia]->y,2)+std::pow(gz[i]-sys->mol->atom[ia]->z,2)));
    return m;
  }
};
int main()
{
  System* s=new System(); int z;
  while (scanf("%d",&z)==1) s->mol->atom.push_back(new Atom(z,3.0*s->mol->atom.size(),0.0,0.0));
  G g(s); g.SetGrid(DFT::GridConfig(75,302,128,true));
  for (int i=0;i<s->mol->Natom();i++) printf("%.10f\n",g.Rmax(i));
  return 0;
}
