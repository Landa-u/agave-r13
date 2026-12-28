/*
This file is part of Agave software.

    Agave is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, version 3 of the License.

    Agave is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with Agave.  If not, see <http://www.gnu.org/licenses/>.

Cite as follows:

R. Flores-Moreno, Agave 2, Guadalajara Jal. (2026)
*/
#ifndef AGV_PROPAGATOR_H
#define AGV_PROPAGATOR_H

#include <iosfwd>
#include <map>
#include <string>
#include <vector>

// Proton addition/removal propagator: input model, keyword registry,
// parser/serializer, initial states and raw routes (phases A/B).
// No poles, residues or affinities are computed here.

// Spin quantities are doubled (two_s=2S, two_ms=2Ms) so half-integers are exact.
struct StateDefinition
{
  std::string id;
  std::string molecule;
  int nalpha=0, nbeta=0;
  int two_s=0, two_ms=0;
  bool enabled=true;
};

// One raw route (initial state, ADDITION/REMOVAL, ALPHA/BETA).
struct RouteDefinition
{
  // Input fields (PROPAGATOR_ROUTE).
  std::string id;
  std::string initial_state;
  std::string process;            // ADDITION | REMOVAL
  std::string spin;               // ALPHA | BETA
  std::vector<int> final_two_s;   // requested 2S_f; empty means AUTO
  bool enabled=true;
  // Derived by BuildPropagatorPlan.
  int final_nalpha=0, final_nbeta=0;
  std::string status;             // READY, DISABLED or BLOCKED_*
  std::string equivalent_route;   // alpha<->beta spin-inversion partner
  bool operator==(const RouteDefinition& o) const;
};

enum class KeywordType
{
  Bool, Enum, EnumList, Text, Count, PositiveCount, AutoPositiveCount,
  Real, PositiveReal, NonNegativeReal
};

// Registry entry shared by every input section (Gate R1a).  A constructor
// (the build is pre-C++14, so no aggregate defaults) keeps the PROPAGATOR
// table's 7-field brace initializers valid.
struct Keyword
{
  const char* name;
  KeywordType type;
  const char* allowed;      // space separated, for Enum/EnumList
  const char* default_value;
  const char* unit;
  const char* dependency;   // enforced in BuildPropagatorPlan
  const char* help;
  const char* aliases;      // space separated alternative spellings
  const char* section;      // input section the key belongs to
  const char* group;        // UI grouping
  bool inverted_bool;       // Bool only: NO/OFF/FALSE switches ON (e.g. DAMPING)
  Keyword(const char* n,KeywordType t,const char* al,const char* d,const char* u,
          const char* dep,const char* h,const char* ali="",
          const char* sec="PROPAGATOR",const char* g="",bool inv=false)
    : name(n),type(t),allowed(al),default_value(d),unit(u),dependency(dep),help(h),
      aliases(ali),section(sec),group(g),inverted_bool(inv) {}
};
using PropagatorKeyword = Keyword;

// Single source of truth for keywords and defaults.
const std::vector<PropagatorKeyword>& PropagatorKeywords();
const std::vector<PropagatorKeyword>& PropagatorRouteKeywords();

struct PropagatorSettings
{
  std::map<std::string,std::string> values;   // canonical text, one per keyword
  std::vector<RouteDefinition> routes;        // PROPAGATOR_ROUTE blocks, input order
  bool block_read=false;                      // not part of the model

  PropagatorSettings();
  const std::string& Text(const std::string& key) const;
  double Real(const std::string& key) const;
  int Int(const std::string& key) const;
  bool Flag(const std::string& key) const;
  std::vector<std::string> List(const std::string& key) const;
  bool Set(const std::string& key,const std::vector<std::string>& tokens,std::string& error);
  bool operator==(const PropagatorSettings& o) const
  { return values==o.values && routes==o.routes; }
};

// Reads one block; the stream is positioned right after its name
// (PROPAGATOR or PROPAGATOR_ROUTE), the next token must be '{'.
bool ReadPropagatorBlock(const std::string& name,std::istream& in,
                         PropagatorSettings& settings,std::string& error);
// Reads a text containing only PROPAGATOR/PROPAGATOR_ROUTE blocks.
bool ParsePropagatorInput(std::istream& in,PropagatorSettings& settings,std::string& error);
// Deterministic: registry order, every keyword written explicitly.
void WritePropagatorInput(std::ostream& out,const PropagatorSettings& settings);

struct PropagatorPlan
{
  int proton_orbitals=0;
  std::vector<StateDefinition> states;
  std::vector<RouteDefinition> routes;
};

std::string PropagatorFamily(int two_s_initial,int two_s_final);   // e.g. S_TO_D
// Validates dependencies, builds certified initial states and raw routes.
// Rejects impossible routes (e.g. REMOVAL with N_sigma=0) before any calculation.
bool BuildPropagatorPlan(const PropagatorSettings& settings,PropagatorPlan& plan,
                         std::string& error);
void WritePropagatorPlan(std::ostream& out,const PropagatorSettings& settings,
                         const PropagatorPlan& plan);

#endif // AGV_PROPAGATOR_H
