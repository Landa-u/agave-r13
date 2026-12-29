#ifndef AGV_PLOT_TYPES_H
#define AGV_PLOT_TYPES_H

#define ISO             0
#define CONTOUR         1
#define COLOURED_ISO    2
#define COLOURED_PLANE  3
#define CURVE           4
#define NPLOT_TYPES     5

#define SOLID_STYLE         0
#define POINTS_STYLE        1
#define TRANSLUCENT_STYLE   2
#define MESH_STYLE          3
#define NPLOT_STYLES        4

#define PALETTE_THERMAL     0
#define PALETTE_CUSTOM      8
#define NPALETTES           9

// How a mapped surface turns its scalar into a colour (gate U3c-3a): one per surface
// and per layer. It never enters the field cache key: a new palette only redraws.
struct ColourMap
{
  int palette=PALETTE_THERMAL;                 // index into palettenames
  int norm=0;                                  // 0 linear, 1 symmetric signed, 2 signed log
  int bands=0,unused=0;                         // 0 continuous; no padding for memcmp
  double custom[2][3]={{0,0,1},{1,0,0}};       // the two ends of PALETTE_CUSTOM
};

#endif // AGV_PLOT_TYPES_H
