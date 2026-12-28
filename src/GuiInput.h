/*
This file is part of Agave software.
*/
// Gate U1a: the GUI reads and writes the .inp through the same registry as agave_batch
// (Lex / Fold / WriteInput), and opens an .inp by running JobManager on the live QM.
#ifndef AGV_GUIINPUT_H
#define AGV_GUIINPUT_H

#include <map>
#include <string>
class QString;   // batch includes this header without Qt
#include <InputModel.h>

class Agave;
class QDialog;

namespace GuiInput {
// What the last Open/Apply read, plus the live settings the GUI controls folded over it.
// Keys the GUI has no control for (PROPAGATOR blocks, RT, ...) survive a save untouched.
InputModel Current(Agave*,const std::string& geometry_leaf,const std::string& job);
// Text of Current(): what Preview shows and Save .inp writes.
std::string CurrentText(Agave*,const std::string& geometry_leaf,const std::string& job);
// Writes the .xyz next to path and the .inp that points to it with a relative path.
bool SaveModel(Agave*,InputModel,const std::string& path,std::string& error);
bool SaveInput(Agave*,const std::string& path,const std::string& geometry_leaf,const std::string& job,std::string& error);
// Syntax (Lex/Fold) of editable text; line 0 when there is none.
bool CheckSyntax(const std::string& text,int& line,std::string& message);
// Whatever JobManager would reject, on a scratch System (nothing is prepared); dir resolves relative paths.
bool CheckSemantics(const std::string& text,const std::string& dir,int& line,std::string& message);
// Whether the input at path is valid, without touching the session (error carries its line).
bool Check(const std::string& path,std::string& error);
// Replaces the live session with the input at path, exactly as JobManager loads it.
bool Open(Agave*,const std::string& path,std::string& error);
// Gate U2: one criterion key, read and written exactly as the .inp would.
// Values: every key the GUI knows (live QM + session model + PROPAGATOR block), as .inp text.
std::map<std::string,std::string> Values(Agave*);
// Applies key=value to the live QM and the session model, with batch's own validation; "" removes a PROPAGATOR block line (back to its default);
// a PROPAGATOR key is checked by PropagatorSettings::Set and creates the block when the session has none.
bool SetKey(Agave*,const std::string& key,const std::string& value,std::string& error);
// ajuste usado por un panel (frecuencias, termo): va al proximo save; "" lo borra
void Remember(const std::string& key,const std::string& value);
std::string Remembered(const std::string& key);   // "" when not set
// Why the engine would not run this input as written; blocking: it cannot run.
QString Warnings(const InputModel&,bool blocking=false);
// Replaces the session's PROPAGATOR_ROUTE blocks. The Fock selector rewrites all of them at once: AUTO route IDs are positional.
void SetRoutes(const std::vector<RouteDefinition>&);
// Puts every criterion the model does not name back to its default (live QM), and every OPT one onto the live OPT.
void ApplyOpt(Agave* agv);   // claves OPT de la sesion sobre OPT::Setup, que las reinicia
void ResetCriteria(Agave*,const InputModel&);
// Whether the session has a PROPAGATOR block (its criteria live there and nowhere else).
bool HasPropagator();
// The session's PROPAGATOR / PROPAGATOR_ROUTE blocks as batch reads them; the defaults when there is none.
bool Propagator(PropagatorSettings&,std::string& error);
// Editable .inp window with live validation; Apply loads it, Save writes it.
QDialog* Preview(Agave*);
}
#endif
