/*
This file is part of Agave software.

Cite as follows:
R. Flores-Moreno, Agave 2, Guadalajara Jal. (2026)
*/
#ifndef AGV_SURFACE_H
#define AGV_SURFACE_H

#include <memory>
#include <string>
#include <vector>
#include <Parameter.h>
#include <PlotTypes.h>

using namespace std;

class System;
class Basis;
class Grid;
class Matrix;

enum SurfaceFieldKind
{
  FIELD_UNKNOWN=0,
  FIELD_GTO,
  FIELD_GTO_DENSITY,
  FIELD_ORBITAL,
  FIELD_ORBITAL_DENSITY,
  FIELD_TOTAL_PARTICLE_DENSITY,
  FIELD_ALPHA_DENSITY,
  FIELD_BETA_DENSITY,
  FIELD_SPIN_DENSITY,
  FIELD_QUANTUM_CHARGE_DENSITY,
  FIELD_TOTAL_RESPONSE_DENSITY,
  FIELD_ALPHA_RESPONSE_DENSITY,
  FIELD_BETA_RESPONSE_DENSITY,
  FIELD_SPIN_RESPONSE_DENSITY,
  FIELD_RESPONSE_CHARGE_DENSITY,
  FIELD_FUKUI_REMOVAL,
  FIELD_FUKUI_ADDITION,
  FIELD_FUKUI_AVERAGE,
  FIELD_SOFTNESS_REMOVAL,
  FIELD_SOFTNESS_ADDITION,
  FIELD_SOFTNESS_AVERAGE,
  FIELD_FUKUI_DUAL,
  FIELD_XC_POTENTIAL,
  FIELD_EPC_ELECTRON_POTENTIAL,
  FIELD_EPC_PROTON_POTENTIAL,
  FIELD_EXTERNAL_POTENTIAL,
  FIELD_COULOMB_POTENTIAL,
  FIELD_LOCAL_KS_POTENTIAL,
  FIELD_CONTACT,
  FIELD_WEIZSAECKER,
  FIELD_PAULI,
  FIELD_KINETIC_DENSITY,
  FIELD_PAIR_DENSITY,
  FIELD_FERMI_HOLE,
  FIELD_INDUCED_DENSITY,
  FIELD_TRANSITION_DENSITY,
  FIELD_DIFFERENCE_DENSITY
};

struct SurfaceFieldData
{
  SurfaceFieldData();

  vector<double> scalar;
  vector<double> gx;
  vector<double> gy;
  vector<double> gz;
  unsigned long grid_revision;
  unsigned long system_revision;
  double minimum;
  double maximum;
  double integral;
  double squared_integral;
  double evaluation_seconds;
  bool valid;
  string error;
};

class Surface
{
  public:
    Surface(System*,Grid*);
    Surface(const Surface&);
    ~Surface();

    System* sys;
    Grid* grid;

    char name[MAXSTR];
    int type;
    int style;
    int species;
    int spin;
    int orbital_number;
    int reference_atom;
    int point_size;
    int line_width;
    int nscalar;
    int triangle_count;
    double iso;
    double color[4];
    unsigned long list;
    shared_ptr<SurfaceFieldData> field;
    shared_ptr<SurfaceFieldData> color_field;
    std::string color_field_name;
    std::string layer;   // Rendering layer this surface belongs to (WinPlot); empty: none
    bool visible;
    double scale[3];     // MIN, MAX, STEP of the colour map or contours when it was built
    ColourMap cmap;      // palette and normalization of the colour map
    int plane_axis;      // Coloured Plane and Contours: the grid layer plane_layer normal to box axis plane_axis+1 (gate U3c-4b)
    int plane_layer;

    bool Compute(void);
    void Build(void);
    void Setup(void);
    void GetCubeValues(int,int,int,double*);
    void GetColorCubeValues(int,int,int,double*);
    void GetDerivatives(double*,double*,double*,double*,double*,double*,int);
    void GetValues(double*,double*,double*,double*,int);
    void GetColorValues(double*,double*,double*,double*,int);
    double Integral(void) const;
    double SquaredIntegral(void) const;
    double Minimum(void) const;
    double Maximum(void) const;
    double EvaluationSeconds(void) const;
    bool IsValid(void) const;
    bool IsSignedField(void) const;
    bool IsNonNegativeField(void) const;
    SurfaceFieldKind FieldKind(void) const;
    bool Available(string* reason=0);   // can it be computed from what the system holds now? needs no grid
    string CacheKey(void) const;
    bool CanReuseField(const Surface&) const;
    void ShareFieldFrom(const Surface&);
    shared_ptr<SurfaceFieldData> FieldData(void) const;
    void SetFieldData(const shared_ptr<SurfaceFieldData>&);
    void SetColorFieldData(const shared_ptr<SurfaceFieldData>&,const std::string&);
    bool SetSampledScalar(const vector<double>&);
    void SetTriangleCount(int);

  protected:
    void EnsureStorage(void);
    bool ValidateField(string*);
    bool BuildStaticField();
    bool BuildPairField();
    bool BuildChargeDensity(bool);
    bool BuildInducedDensity(void);
    bool BuildExcitedDensity(bool difference);
    bool BuildParticleDensity(int,int,bool);
    bool BuildDensityLike(Matrix*,Matrix*,Basis*,const char*,vector<double>*);
    bool BuildFukui(void);
    bool BuildLocalPotential(void);
    bool BuildGTO(bool);
    bool BuildOrbital(bool);
    void FinalizeField(void);
    double Integrate(const vector<double>&) const;
    double ExpectedIntegral(bool*) const;
    void BuildGradient(void);
    bool Interpolate(const vector<double>&,double,double,double,double*) const;
    void SetError(const string&);
};

#endif // AGV_SURFACE_H
