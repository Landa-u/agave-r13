#ifndef AGV_PERIODIC_LAYOUT_H
#define AGV_PERIODIC_LAYOUT_H
// Periodic-table geometry and families for the Builder palette (Qt-free, so
// tests can check it).  The table shows Z=1..118; the engine knows Z<=MAXATNUM.
#include <Parameter.h>

static const int PERIODIC_Z_MAX=118;
static const int PERIODIC_COLUMNS=18, PERIODIC_ROWS=9;   // rows 7-8: f-block, no blank row
static const int PERIODIC_CELL_MIN_W=18, PERIODIC_CELL_H=34, PERIODIC_SPACING=1;

// Column/row of element z; La/Ac stay in group 3, Ce-Lu / Th-Lr fill rows 7/8.
inline bool PeriodicCell(int z,int& col,int& row)
{
  if (z<1 || z>PERIODIC_Z_MAX) return false;
  if (z==1) { col=0; row=0; return true; }
  if (z==2) { col=17; row=0; return true; }
  if (z>=58 && z<=71)  { col=3+(z-58); row=7; return true; }
  if (z>=90 && z<=103) { col=3+(z-90); row=8; return true; }
  static const int start[]={3,11,19,37,55,87};   // first Z of periods 2..7
  int p=5; while (z<start[p]) --p;
  row=p+1;
  const int k=z-start[p];
  if (p<2) col=k<2?k:k+10;                // s block, then p block at groups 13-18
  else if (p<4) col=k;                    // periods 4-5: 18 consecutive
  else col=k<3?k:3+z-(p==4?72:104);      // periods 6-7: d/p after the f block
  return true;
}

// Z>MAXATNUM is drawn but not supported by the engine.
inline const char *PeriodicSymbol(int z,const char *const engine[])
{
  static const char *heavy[]={"Rf","Db","Sg","Bh","Hs","Mt","Ds","Rg","Cn","Nh","Fl","Mc","Lv","Ts","Og"};
  return z<=MAXATNUM?engine[z]:heavy[z-104];
}
inline const char *PeriodicName(int z,const char *const engine[])
{
  static const char *heavy[]={"RUTHERFORDIUM","DUBNIUM","SEABORGIUM","BOHRIUM","HASSIUM","MEITNERIUM",
    "DARMSTADTIUM","ROENTGENIUM","COPERNICIUM","NIHONIUM","FLEROVIUM","MOSCOVIUM","LIVERMORIUM",
    "TENNESSINE","OGANESSON"};
  return z<=MAXATNUM?engine[z]:heavy[z-104];
}

enum PeriodicFamilyId
{
  PF_NONMETAL, PF_NOBLE, PF_ALKALI, PF_ALKALINE, PF_METALLOID, PF_HALOGEN,
  PF_TRANSITION, PF_POST, PF_LANTHANIDE, PF_ACTINIDE, PF_COUNT
};
static const char *PERIODIC_FAMILY_NAME[PF_COUNT]={"Nonmetal","Noble gas","Alkali","Alkaline earth",
  "Metalloid","Halogen","Transition","Post-transition","Lanthanide","Actinide"};
// Light tones: dark text (#152033) keeps WCAG contrast >= 4.5 on every family.
static const unsigned PERIODIC_FAMILY_RGB[PF_COUNT]={0x8FD18B,0xB9A7F0,0xF29B8C,0xF4C77E,
  0x9FD3C7,0xE6E07A,0x8EC1F2,0xC3CBD6,0xF2B3DA,0xE8A6B8};
static const unsigned PERIODIC_TEXT_RGB=0x152033;

inline int PeriodicFamily(int z)
{
  if (z>=57 && z<=71) return PF_LANTHANIDE;
  if (z>=89 && z<=103) return PF_ACTINIDE;
  switch (z)
  {
    case 1: case 6: case 7: case 8: case 15: case 16: case 34: return PF_NONMETAL;
    case 2: case 10: case 18: case 36: case 54: case 86: case 118: return PF_NOBLE;
    case 3: case 11: case 19: case 37: case 55: case 87: return PF_ALKALI;
    case 4: case 12: case 20: case 38: case 56: case 88: return PF_ALKALINE;
    case 5: case 14: case 32: case 33: case 51: case 52: return PF_METALLOID;
    case 9: case 17: case 35: case 53: case 85: case 117: return PF_HALOGEN;
    case 13: case 31: case 49: case 50: case 81: case 82: case 83: case 84:
    case 113: case 114: case 115: case 116: return PF_POST;
  }
  return PF_TRANSITION;
}

// Selected quantum H from System::QuantumHydrogensMode(): NONE, ALL or one
// selector per H (validated by System::ResolveQuantumHydrogenOwners).  In
// HARTREE_PRODUCT mode these supply the particles; occupations stay zero.
inline int SelectedQuantumHydrogens(const char *mode,int hydrogens_in_geometry)
{
  if (!mode || !*mode) return 0;
  const char *none="NONE",*all="ALL";
  bool is_none=true,is_all=true;
  for (int i=0;mode[i] || none[i];++i) if (!mode[i] || (mode[i]|32)!=(none[i]|32)) { is_none=false; break; }
  for (int i=0;mode[i] || all[i];++i)  if (!mode[i] || (mode[i]|32)!=(all[i]|32))  { is_all=false; break; }
  if (is_none) return 0;
  if (is_all) return hydrogens_in_geometry;
  int tokens=0;
  for (int i=0;mode[i];++i) if (mode[i]!=' ' && (i==0 || mode[i-1]==' ')) ++tokens;
  return tokens;
}
#endif
