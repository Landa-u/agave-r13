/*
This file is part of Agave software.
*/
#include <Criteria.h>
#include <string.h>
#include <algorithm>
#include <cctype>

static const Criterion table[]={
  {"thermodynamic_change","TOLERANCE",false},   // energy change of every SCF; the thermal SCF will reuse it
  {"global_residual","RESIDUAL_TOLERANCE",false},
  {"block_residual","RESIDUAL_TOLERANCE",false},
  {"density_guard","DENSITY_TOLERANCE",false},
  {"orthonormality","ORTHONORMALITY_TOLERANCE",false},
  {"idempotency","IDEMPOTENCY_TOLERANCE",false},
  {"symmetry","SYMMETRY_TOLERANCE",false},
  {"adft_fit","FIT_TOLERANCE",true},
  {"adft_minmax","MINMAX_TOLERANCE",true},
  {"aux_metric_solve","",true},   // G x = b: last iterative-refinement correction against G_SOLVE_LIMIT
  {"spin_contamination","SPIN_CONTAMINATION_TOLERANCE",false},
  // OPT and relaxed scan (written to opt_criteria; no theory profile of their own)
  {"opt_convergence","",false},
  {"max_force","OPT_MAX_FORCE",false},
  {"rms_force","OPT_RMS_FORCE",false},
  {"max_displacement","OPT_MAX_DISPLACEMENT",false},
  {"rms_displacement","OPT_RMS_DISPLACEMENT",false},
  {"armijo","OPT_ARMIJO",false},
  {"force_verified","",false},
  {"gradient_complete","",false},
  {"scf_certified","",false},
  {"scan_residual","CONSTRAINT_TOLERANCE",false},
  // MP2 (rows of mp2_audit, mp2_denominators and hf_spin_diagnostics)
  {"mp2_denominator_zero","MP2_DENOMINATOR_ZERO",false},
  {"mp2_denominator_warning","MP2_DENOMINATOR_WARNING",false},
  {"mp2_amplitude_warning","MP2_AMPLITUDE_WARNING",false},
  {"mp2_amplitude_nonperturbative","MP2_AMPLITUDE_NONPERTURBATIVE",false},
  {"mp2_sector_sum","MP2_SECTOR_SUM_TOLERANCE",false},
  {"mp2_counting","MP2_COUNTING_TOLERANCE",false},
  {"mp2_spin","MP2_SPIN_TOLERANCE",false},
  {"mp2_memory","MP2_MEMORY_MB",false},
  {"mp2_stability","",false},   // orbital Hessian not implemented: reported PARTIAL, never FAIL
  // propagator (rows of propagator_certification, propagator_eta, propagator_active_space)
  {"propagator_pole","POLE_TOL",false},
  {"propagator_hermiticity","HERMITICITY_TOL",false},
  {"propagator_sum_rule","SUM_RULE_ABS_TOL",false},
  {"propagator_spin","SPIN_CONTAMINATION_MAX",false},
  {"propagator_metric_condition","POLE_TOL",false},   // precision bound eps*cond^2*|h,g| against the pole tolerance
  {"propagator_residue_positive","",false},
  {"propagator_eta_independence","ETA_SHIFT_TOL",false},
  {"propagator_active_space","ACTIVE_SPACE_SHIFT_TOL",false},
};

const Criterion* FindCriterion(const char* name)
{
  for(const Criterion& c:table)if(strcmp(c.name,name)==0)return &c;
  return 0;
}

bool CriterionApplies(const char* name,bool adft)
{
  const Criterion* c=FindCriterion(name);
  return !c||adft||!c->adft_only;
}

CritState ParseState(const std::string& text)
{
  std::string u=text;
  std::transform(u.begin(),u.end(),u.begin(),[](unsigned char ch){return std::toupper(ch);});
  std::replace(u.begin(),u.end(),' ','_');
  const auto has=[&](const char* s){return u.find(s)!=std::string::npos;};
  // negatives first: NOT_CERTIFIED contains CERTIFIED
  if(has("NOT_RUN")||has("NOT_IMPLEMENTED")||has("NOT_AVAILABLE")||has("SKIPPED"))return CRIT_NOT_RUN;
  if(has("NOT_CERTIFIED")||has("NOT_CONVERGED")||has("FAIL"))return CRIT_NOT_CERTIFIED;
  if(has("PARTIAL")||has("WARNING"))return CRIT_PARTIAL;
  if(has("CERTIFIED")||has("CONVERGED")||u=="PASS")return CRIT_CERTIFIED;
  return CRIT_INFO;
}

const char* StateText(CritState s)
{
  static const char* t[]={"CERTIFIED","PARTIAL","NOT CERTIFIED","NOT RUN","INFO"};
  return t[s];
}
