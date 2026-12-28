/*
This file is part of Agave software.
*/
// Gate U3b-3d-2: the G1PP page of Properties. The Fock-space selector (GuiFock) and every other key of the
// PROPAGATOR block in four folds (Theory, Convergence, Certification, Output), written through GuiInput::SetKey; Go runs the
// propagator on the converged SCF in a scratch folder of the session, Stop cancels between
// stages, Save results copies its .txt and .csv files wherever the user says.
#ifndef AGV_GUIPROPAGATOR_H
#define AGV_GUIPROPAGATOR_H
#include <functional>
class Agave;
class QString;
class QWidget;
namespace GuiPropagator {
// tell(event,a,b) follows a run: "start" (a: the stages this run has, space separated), "stage" (a: the stage that
// starts), "partial" (a: table, b: its CSV so far), "finished" (a: base of the tables, b: status, whatever it is).
// "stage" and "partial" come from the worker thread, the other two from the GUI thread.
typedef std::function<void(const char* event,const QString& a,const QString& b)> Tell;
QWidget* Create(Agave*,QWidget* parent,Tell tell=Tell());
}
#endif
