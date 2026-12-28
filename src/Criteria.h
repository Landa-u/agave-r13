/*
This file is part of Agave software.
*/
#ifndef AGV_CRITERIA_H
#define AGV_CRITERIA_H

#include <string>

// One entry per certification criterion: the input key that sets its threshold and the
// theory profile it belongs to. HF profile = Hartree-Fock / Hartree-None; ADFT profile = every other method.
struct Criterion {
  const char* name;
  const char* key;       // input key of the threshold, "" when it has none
  bool adft_only;
};

// The one state vocabulary of Certification, Telemetry and certification.csv.
enum CritState { CRIT_CERTIFIED,CRIT_PARTIAL,CRIT_NOT_CERTIFIED,CRIT_NOT_RUN,CRIT_INFO };
CritState ParseState(const std::string& text);   // any status string an emitter writes (PASS, NOT_CONVERGED, WARNING...)
const char* StateText(CritState);

const Criterion* FindCriterion(const char* name);
bool CriterionApplies(const char* name,bool adft);   // unknown names always apply

#endif
