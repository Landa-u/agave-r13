#ifndef AGV_EPC_FUNCTIONAL_H
#define AGV_EPC_FUNCTIONAL_H

#include <string>

struct EPCResult
{
  EPCResult() : energy_density(0.0), electron_potential(0.0), proton_potential(0.0), electron_gradient(0.0) {}
  double energy_density;
  double electron_potential;
  double proton_potential;
  double electron_gradient;   // factor de grad n- en el potencial debil
};

// h(n,g) y sus derivadas; g=|grad n|^2
struct BNTerms
{
  BNTerms() : h(0.0), n(0.0), g(0.0), nn(0.0), ng(0.0), gg(0.0) {}
  double h,n,g,nn,ng,gg;
};

// forma gga: barbiellini 1995 (prb 51, 7341), arxiv:1308.5808 ec 5
// 0.22 es de la lda de arponen-pajanne; usarlo con bn es una extrapolacion
#define BN_ALPHA 0.22

class EPCFunctional
{
  public:
    // deMon2k QPNECEPC17 parametrization supplied with this project:
    // A=2.35, B=2.4, C=6.6 and a density cutoff of 1e-10 bohr^-3.
    static EPCResult EPC17_2(double rho_e,double rho_p);
    // segundas derivadas de E: ee=d2E/dre2, ep=d2E/dre drp, pp=d2E/drp2
    static void Kernel17_2(double rho_e,double rho_p,double &ee,double &ep,double &pp);
    // Boronski-Nieminen (PRB 34, 3820), limite de densidad de positron -> 0: E=n+ eps(rs(n-)),
    // eps en Ry en la fuente, aqui en Hartree. Sin autointeraccion del positron.
    static bool BNGradient(double n,double g,double alpha,BNTerms &h);
    static EPCResult BNPositron(double rho_e,double rho_pos,double g=0.0,double alpha=0.0);
    // kind: 1 = EPC17-2 (electron-proton), 2 = BN, 3 = BN-GGA (electron-positron)
    // aviso para la salida; vacio si el funcional no es experimental
    static std::string Warning(const char *name);
    static EPCResult Pair(int kind,double rho_e,double rho_x,double g=0.0);
};

#endif
