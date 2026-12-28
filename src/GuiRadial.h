/*
This file is part of Agave software.
*/
// Gate Radial-2: the Radial tab of the Angular output. One species at a time, two plots side by side:
// the spherical average of the density about the origin, rho(r), and 4 pi r^2 rho(r); alpha and beta over
// the total, marks at <r>, the 99.9 % radius and the maximum of each plot, the one-center norm check of
// batch, log rho and a bohr / angstrom switch that only changes what is drawn.
#ifndef AGV_GUIRADIAL_H
#define AGV_GUIRADIAL_H
#include <string>
class QWidget;
namespace GuiRadial {
QWidget* Create(QWidget* parent);
// radial: the angular_radial table; analysis: the static_analysis table of the same run (both as batch writes
// them). An empty radial table empties the tab.
void Show(QWidget* tab,const std::string& radial,const std::string& analysis);
// What the tab shows, in one line (selftest).
std::string Describe(QWidget* tab);
}
#endif
