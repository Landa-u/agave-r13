#ifndef AGV_PRFO_H
#define AGV_PRFO_H

#include <vector>

// pasos RFO / P-RFO y actualizaciones de Hessiano (deMon prfo.f, msp.f, updtrust.f). Sin QM.

// a simetrica n x n; w ascendente, v por columnas (v[i*n+k] = componente i del modo k)
void SymmetricEigen(std::vector<double> a,int n,std::vector<double>& w,std::vector<double>& v);

struct PRFO
{
  int follow=-1;                  // modo que se maximiza al inicio; -1: minimizacion
  std::vector<double> direction;  // si no esta vacio, manda sobre follow (maximo solapamiento)
  int negative=0;                 // autovalores negativos del ultimo Hessiano
  double followed_eigenvalue=0.0;

  // s: paso con |s|<=trust; predicted: cambio de energia del modelo cuadratico
  void Step(const std::vector<double>& h,const std::vector<double>& g,double trust,std::vector<double>& s,double& predicted);
};

// MSP (Bofill) o SR1 sobre el Hessiano directo; false: sin cambios
bool UpdateMSP(std::vector<double>& h,const std::vector<double>& delta,const std::vector<double>& gamma,bool sr1);
// radio de confianza segun ratio = cambio real / predicho
void UpdateTrust(double& trust,double ratio,double length,bool ts,double maximum);

#endif
