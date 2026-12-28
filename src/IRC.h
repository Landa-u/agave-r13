#ifndef AGV_IRC_H
#define AGV_IRC_H

#include <string>

class QM;
class System;

// claves IRC_* de la entrada (defaults de deMon2k)
struct IRCSettings
{
  bool requested=false,mass_weighted=true;
  int max_steps=50;
  double step=0.1,tolerance=3.0e-4,hessian_step=0.005;   // bohr*amu^1/2, a.u., angstrom
  std::string direction="BOTH";                          // BOTH, FORWARD, BACKWARD
};

// camino desde el TS actual (deMon2k pes/irc); <base>_irc_path.csv y .xyz
bool RunIRC(QM*,System*,const IRCSettings&,const char* base,std::string& error);

#endif
