// G2: periodic palette geometry, families, contrast and width budget.
#include <cassert>
#include <cmath>
#include <cstdio>
#include <set>
#include <PeriodicLayout.h>

static double Lum(unsigned rgb)
{
  double c[3]={double(rgb>>16&255),double(rgb>>8&255),double(rgb&255)};
  for (double& x:c) { x/=255.0; x=x<=0.03928?x/12.92:std::pow((x+0.055)/1.055,2.4); }
  return 0.2126*c[0]+0.7152*c[1]+0.0722*c[2];
}

int main()
{
  std::set<int> used;
  int col,row;
  for (int z=1;z<=PERIODIC_Z_MAX;++z)
  {
    assert(PeriodicCell(z,col,row));
    assert(col>=0 && col<PERIODIC_COLUMNS && row>=0 && row<PERIODIC_ROWS);
    assert(used.insert(row*100+col).second);   // one element per cell
  }
  assert(used.size()==118);
  assert(!PeriodicCell(0,col,row) && !PeriodicCell(119,col,row));
  // Spot checks: H, He, B, K, Kr, La, Ce, Lu, Hf, Ac, Th, Lr, Rf, Og.
  const int expect[][3]={{1,0,0},{2,17,0},{5,12,1},{19,0,3},{36,17,3},{57,2,5},{58,3,7},
    {71,16,7},{72,3,5},{89,2,6},{90,3,8},{103,16,8},{104,3,6},{118,17,6}};
  for (const auto& e:expect) { PeriodicCell(e[0],col,row); assert(col==e[1] && row==e[2]); }
  // f-block glued to the main table: rows 0..8 all used, no blank row.
  for (int r=0;r<PERIODIC_ROWS;++r) { bool any=false; for (int c=0;c<18;++c) any|=used.count(r*100+c)>0; assert(any); }
  // Families: group membership spot checks and WCAG AA contrast of the text.
  assert(PeriodicFamily(1)==PF_NONMETAL && PeriodicFamily(10)==PF_NOBLE && PeriodicFamily(55)==PF_ALKALI);
  assert(PeriodicFamily(57)==PF_LANTHANIDE && PeriodicFamily(103)==PF_ACTINIDE && PeriodicFamily(26)==PF_TRANSITION);
  assert(PeriodicFamily(35)==PF_HALOGEN && PeriodicFamily(14)==PF_METALLOID && PeriodicFamily(82)==PF_POST);
  for (int f=0;f<PF_COUNT;++f)
  {
    const double a=Lum(PERIODIC_FAMILY_RGB[f]),b=Lum(PERIODIC_TEXT_RGB);
    assert((std::max(a,b)+0.05)/(std::min(a,b)+0.05)>=4.5);
  }
  // Minimum table width fits the default Observatory dock (460 px) with the
  // nested margins: builder 24 + card 16 + group box 10 + palette 6 + scrollbar 16.
  const int width=PERIODIC_COLUMNS*PERIODIC_CELL_MIN_W+(PERIODIC_COLUMNS-1)*PERIODIC_SPACING+24+16+10+6+16;
  assert(width<=460);
  assert(PERIODIC_SPACING>=1 && PERIODIC_SPACING<=2);
  // Quantum-H selection: NONE, ALL, single, multiple (labels or indices).
  assert(SelectedQuantumHydrogens("NONE",4)==0 && SelectedQuantumHydrogens("none",4)==0);
  assert(SelectedQuantumHydrogens("ALL",4)==4 && SelectedQuantumHydrogens("All",0)==0);
  assert(SelectedQuantumHydrogens("H3",4)==1 && SelectedQuantumHydrogens("2 5 H7",4)==3);
  assert(SelectedQuantumHydrogens("",4)==0 && SelectedQuantumHydrogens(0,4)==0);
  assert(SelectedQuantumHydrogens("ALLX",4)==1 && SelectedQuantumHydrogens("NON",4)==1);
  std::printf("Periodic palette: 118 cells, glued f-block, families, contrast, width %d<=460: PASS\n",width);
  return 0;
}
