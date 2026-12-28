// Gate R1b: shared lexical layer, typed model and writer for the .inp format.
// Pure std (no Qt/Agave types) so it can be unit tested alone.
#ifndef AGV_INPUTMODEL_H
#define AGV_INPUTMODEL_H

#include <iosfwd>
#include <map>
#include <string>
#include <vector>
#include <Propagator.h>   // Keyword / KeywordType (std-only header)

struct Statement
{
  std::string key;                  // canonical name
  std::string alias;                // spelling used in the file
  std::vector<std::string> tokens;  // raw value tokens
  std::vector<std::string> block;   // PROPAGATOR*: raw lines after '{' up to and including '}'
  int line=0;
};

// Scalar keys (last write wins) and structured keys (kept in order).
const std::vector<Keyword>& InputKeywords();

// Statements in order of appearance.  false + error on unknown key, truncated value
// or malformed block; stops at END like JobManager::Load.
bool Lex(std::istream& in,std::vector<Statement>& out,std::string& error);

// Typed model.  Folding applies Load's order rules, so WriteInput can emit canonical order:
// a later GEOMETRY drops earlier electron GAS (Load resets nalpha/nbeta), later keys overwrite.
struct InputModel
{
  bool has_geometry=false;
  std::string geometry_format, geometry_path;          // format "XYZ" or a ReadFile format word
  std::vector<std::pair<std::string,std::string> > basis;                  // TYPE -> basis name
  std::vector<std::pair<std::string,std::string> > gas;                    // "TYPE SPIN" -> occupation
  bool has_quantum_hydrogens=false;
  std::vector<std::string> quantum_hydrogens;          // ALL | NONE | labels / one-based indices
  std::string grid, grid_block;                        // "75x302", "128" (as written)
  std::vector<Statement> scans;                        // at most 2 are valid; kept as written
  std::vector<Statement> propagator;                   // PROPAGATOR / PROPAGATOR_ROUTE blocks, in order
  std::map<std::string,std::string> values;            // scalar key -> raw text (bools ON/OFF)
  int opt=-1, rt=-1, screening=-1;                     // tri-state switches: last write wins
};

InputModel Fold(const std::vector<Statement>& statements);
std::string WriteInput(const InputModel& model);
// Makes relative file paths absolute against the directory of the file the model was read
// from, so the text can be written elsewhere (Load resolves them against the .inp location).
void RebasePaths(InputModel& model,const std::string& from_dir);

#endif
