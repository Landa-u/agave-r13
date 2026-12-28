/*
This file is part of Agave software.
*/
#ifndef AGV_PROPAGATORFOCK_H
#define AGV_PROPAGATORFOCK_H

#include <iosfwd>
#include <map>
#include <set>
#include <string>
#include <vector>

#include <Propagator.h>

// Fock space of the proton propagator, as data for the Properties tab.
// Kets have one slot per proton spin orbital, alpha and beta interleaved
// (1a, 1b, 2a, 2b, ...): up = alpha proton, down = beta proton, 0 = empty.

// propagator_fock.csv: every sector (N, Nalpha, Nbeta) from all-alpha to all-beta for each N
// the PROCESS reaches, with its spin-pure multiplets expanded in kets.
void WritePropagatorFock(std::ostream& out,const PropagatorSettings& settings,const PropagatorPlan& plan);
// propagator_routes.csv: one edge per (route, admissible final multiplet), selected or not.
void WritePropagatorRoutes(std::ostream& out,const PropagatorPlan& plan);

// Selector of the Properties tab (gate U3b-3d-2b): the kets of a column and what is chosen.

struct FockKet
{
  std::string ket;           // empty: the sector is over the cap, one entry stands for all of it
  int nalpha=0, nbeta=0;
  unsigned alpha=0, beta=0;  // SpinCSF occupation masks
  std::vector<int> two_s;    // multiplets with a CSF that holds this ket, ascending
  double determinants=0;     // size of its sector
};
// Every ket of the n-proton column, sectors from all-alpha to all-beta.
std::vector<FockKet> FockColumn(int norb,int n,int max_determinants);
// "ket coefficient" lines of the two_s CSFs of a sector, as propagator_fock.csv gives them.
std::string FockExpansion(int norb,int nalpha,int nbeta,int two_s);

// A route named by what it is, not by its positional ID: initial (2S, 2Ms), process and proton spin.
struct FockRoute
{
  int two_s, two_ms;
  std::string process, spin;
  bool operator<(const FockRoute& o) const;
  bool operator==(const FockRoute& o) const { return !(*this<o) && !(o<*this); }
};
// The final 2S kept by each chosen route; a route that is absent or empty does not run.
typedef std::map<FockRoute,std::set<int> > FockSelection;
FockRoute FockKey(const PropagatorPlan& plan,const RouteDefinition& route);
// all: every route the selector can offer with the settings' particles, orbitals and PROCESS.
// now and chosen: what the settings would run.  Settings that offer routes but cannot run as written
// (e.g. a multiplet that no longer fits) give true with nothing chosen and the reason in error.
bool ReadFockSelection(const PropagatorSettings& settings,PropagatorPlan& all,PropagatorPlan& now,
                       FockSelection& chosen,std::string& error);
// Rewrites INITIAL_MULTIPLETS, the route filters (ALL, BOTH, AUTO, AUTO) and the PROPAGATOR_ROUTE
// blocks so that batch runs exactly chosen; a route chosen in full needs no block.
bool WriteFockSelection(PropagatorSettings& settings,const FockSelection& chosen,std::string& error);

#endif // AGV_PROPAGATORFOCK_H
