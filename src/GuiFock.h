/*
This file is part of Agave software.
*/
// Gate U3b-3d-2b: the Fock-space selector of the G1PP page. A count of spatial orbitals and
// Addition / Removal / Both above the kets of N (and N+1, N-1) protons, each with its Ms and one
// chip per multiplet it takes part in. A chosen ket stands for its sector and multiplets (batch
// starts from the lowest root of each); the exits are chosen the same way in the other column.
// Every edit is written to the session as INITIAL_MULTIPLETS and PROPAGATOR_ROUTE blocks.
#ifndef AGV_GUIFOCK_H
#define AGV_GUIFOCK_H
#include <functional>
#include <string>
class Agave;
class QString;
class QWidget;
namespace GuiFock {
// changed(what) is called after every edit the selector wrote (or could not write) to the session.
QWidget* Create(Agave*,QWidget* parent,std::function<void(const QString&)> changed);
// Shows what the session holds.
void Sync(QWidget* selector);
// Selftest: what is shown, and a real click on a ket (chip "") or on one of its chips ("S", "D", "T", "Q").
std::string Describe(QWidget* selector);
bool Press(QWidget* selector,const std::string& ket,const std::string& chip);
}
#endif
