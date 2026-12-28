#ifndef AGV_DHS_H
#define AGV_DHS_H

#include <ostream>
#include <string>
#include <vector>

class Engine;

// Dewar-Healy-Stewart: acerca el extremo mas bajo al mas alto y lo minimiza a distancia fija
class DHS
{
  public:
    DHS(Engine* e) : engine(e) {}
    double distance_tolerance=0.4;  // bohr, norma cartesiana
    double shrink=0.2;              // fraccion de la distancia por ciclo
    int max_cycles=60;

    // a, b en bohr, mismo orden atomico; b se superpone sobre a
    bool Run(std::vector<double> a,std::vector<double> b,std::ostream& table);
    std::vector<double> guess,direction;  // punto medio y b-a al terminar
    double distance=0.0;
    std::string failure;

    static void Align(const std::vector<double>& reference,std::vector<double>& x);

  private:
    Engine* engine;
};

#endif
