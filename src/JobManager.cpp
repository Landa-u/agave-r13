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
#include <string.h>
#include <math.h>
#include <cctype>

#include <iostream>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

#include <ADPT.h>
#include <Atom.h>
#include <AgaveVersion.h>
#include <Basis.h>
#include <Checkpoint.h>
#include <Element.h>
#include <Global.h>
#include <Gradient.h>
#include <DHS.h>
#include <Engine.h>
#include <Hessian.h>
#include <Vibrations.h>
#include <Thermo.h>
#include <NMR.h>
#include <InputModel.h>
#include <JobManager.h>
#include <MPPT.h>
#include <OPT.h>
#include <Propagator.h>
#include <PropagatorRun.h>
#include <QM.h>
#include <RelaxedScan.h>
#include <StaticAnalysis.h>
#include <DeltaSCF.h>
#include <RTADFT.h>
#include <SCF.h>
#include <Set.h>
#include <Species.h>
#include <Structure.h>
#include <System.h>
#include <Units.h>
#include <Vector.h>
/*
#include <GaussianGas.h>
#include <Propagator.h>
#include <MPPT.h>
#include <GW.h>
#include <Symmetry.h>
*/

using namespace std;

JobManager::JobManager(System* isys,const char* iinput_file,QM* external,bool prepare)
{
  sys = isys;
  strncpy(input_file,iinput_file ? iinput_file : "Agave.inp",MAXSTR-1);
  input_file[MAXSTR-1]='\0';

  const char* slash=strrchr(input_file,'/');
  if (slash)
  {
    size_t n=size_t(slash-input_file);
    if (n>=MAXSTR) n=MAXSTR-1;
    memcpy(input_directory,input_file,n);
    input_directory[n]='\0';
    if (n==0) strcpy(input_directory,"/");
  }
  else strcpy(input_directory,".");
  snprintf(output_directory,MAXSTR,"%s",input_directory);

  snprintf(output_file,MAXSTR,"Agave.out");
  snprintf(result_base,MAXSTR,"Agave");
  input_valid=true;
  gradient_requested=false;
  opt_requested=false;
  opt_max_cycles=100;
  opt_step=0.05;
  opt_max_force=3.0e-4;
  opt_rms_force=1.0e-4;
  opt_max_displacement=1.2e-3;
  opt_rms_displacement=8.0e-4;
  strcpy(opt_method,"BFGS");
  strcpy(opt_linesearch,"ARMIJO");
  opt_hessian.clear(); opt_update.clear(); dhs_product.clear(); opt_follow=1; scan_ts=false;
  md=MDSettings();
  irc=IRCSettings();
  restart_checkpoint_requested=false;
  restart_checkpoint[0]='\0';
  rt_requested=false;
  rt_steps=0;
  rt_inner_max=50;
  rt_timestep_as=4.0;
  rt_fock_tolerance=1.0e-8;
  rt_energy_tolerance=1.0e-7;
  strcpy(rt_field_type,"NONE");
  rt_field_amplitude[0]=rt_field_amplitude[1]=rt_field_amplitude[2]=0.0;
  rt_gaussian_center_as=10.0;
  rt_gaussian_sigma_as=2.0;
  rt_gaussian_omega_au=0.1;

  qm = external ? external : new QM(sys);
  /*
  // Hartree-Fock is default method
  qchem->ChangeMethod("Hartree-Fock",ELECTRON);
  qchem->ChangeMethod("Hartree-Fock",PROTON);

  // Default SPBE method
  int spin,type;
  for (type=0;type<NTYPES;type++)
    for (spin=0;spin<NSPIN;spin++)
      strcpy(qchem->spbe_method[type][spin], "GPD");

  qchem->ChangeGuess("Core",ELECTRON);
  qchem->ChangeGuess("Core",PROTON);
  */
  Load();
  if (input_valid && restart_checkpoint_requested && prepare)
  {
    string checkpoint_error;
    const string asked=qm->GridRadialName();
    if (!Checkpoint::Load(qm,restart_checkpoint,&checkpoint_error))
    {
      cerr << "AGAVE RESTART ERROR: " << checkpoint_error << endl;
      input_valid=false;
    }
    else if (grid_radial_set && asked!=qm->GridRadialName())
      cerr << "AGAVE RESTART WARNING: GRID_RADIAL " << asked << " ignored; the checkpoint uses "
           << qm->GridRadialName() << "." << endl;
  }
  else if (input_valid && prepare) qm->PrepareForSCF(true);
  else cerr << "AGAVE INPUT ERROR: calculation setup aborted." << endl;
  //Load2();
}


void JobManager::ResolveInputPath(const char* path,char* resolved) const
{
  if (!path || !resolved) return;
  if (path[0]=='/' || strcmp(input_directory,".")==0)
    snprintf(resolved,MAXSTR,"%s",path);
  else
    snprintf(resolved,MAXSTR,"%s/%s",input_directory,path);
}

namespace {

std::string UpperAscii(std::string s)
{
  for (std::size_t i = 0; i < s.size(); ++i)
    s[i] = static_cast<char>(std::toupper(static_cast<unsigned char>(s[i])));
  return s;
}

const std::unordered_map<std::string,int>& TypeWordMap()
{
  static const std::unordered_map<std::string,int> map = {
    {"ELECTRON", ELECTRON},
    {"POSITRON", POSITRON},
    {"HYDROGEN", HYDROGEN},
    {"PROTON", PROTON}
  };
  return map;
}

const std::unordered_map<int,std::string>& TypeNumberMap()
{
  static const std::unordered_map<int,std::string> map = {
    {ELECTRON, "ELECTRON"},
    {POSITRON, "POSITRON"},
    {HYDROGEN, "HYDROGEN"},
    {PROTON, "PROTON"}
  };
  return map;
}

const std::unordered_map<std::string,int>& SpinWordMap()
{
  static const std::unordered_map<std::string,int> map = {
    {"ALPHA", ALPHA},
    {"BETA", BETA}
  };
  return map;
}

const std::unordered_map<int,std::string>& SpinNumberMap()
{
  static const std::unordered_map<int,std::string> map = {
    {ALPHA, "ALPHA"},
    {BETA, "BETA"}
  };
  return map;
}

} // namespace

int JobManager::TypeWordToNumber( const std::string& word )
{
  const auto& map = TypeWordMap();
  const auto it = map.find(UpperAscii(word));
  if (it != map.end())
    return it->second;

  cerr << "Unknown species label [" << word << "]" << endl;
  return -1;
}

std::string JobManager::TypeNumberToWord( int n )
{
  const auto& map = TypeNumberMap();
  const auto it = map.find(n);
  if (it != map.end())
    return it->second;
  return "UNKNOWN";
}

int JobManager::SpinWordToNumber( const std::string& word )
{
  const auto& map = SpinWordMap();
  const auto it = map.find(UpperAscii(word));
  if (it != map.end())
    return it->second;

  cerr << "Unknown spin label [" << word << "]" << endl;
  return -1;
}

std::string JobManager::SpinNumberToWord( int n )
{
  const auto& map = SpinNumberMap();
  const auto it = map.find(n);
  if (it != map.end())
    return it->second;
  return "UNKNOWN";
}

void JobManager::Load()
{
  char key[MAXSTR],word[MAXSTR],word2[MAXSTR],path[MAXSTR];
  int spin,type;

  ifstream file(input_file);
  if ( file.fail() )
  {
    cout << "Error opening input file [" << input_file << "]" << endl;
    return;
  }

  // Gate R2: the shared lexical layer splits the file into statements; each one is
  // then interpreted below exactly as before, from a stream holding only its tokens.
  vector<Statement> statements;
  string lex_error;
  const bool lexed = Lex(file,statements,lex_error);
  file.close();

  for (size_t is=0; is<statements.size(); ++is)
  {
    const Statement& statement = statements[is];
    error_line = statement.line;   // meaningful only when the loop ends invalid
    snprintf(key,MAXSTR,"%s",statement.alias.c_str());
    string text;
    for (size_t i=0; i<statement.tokens.size(); ++i) text += (i?" ":"") + statement.tokens[i];
    if (!statement.block.empty())
    {
      text = "{\n";
      for (size_t i=0; i<statement.block.size(); ++i) text += statement.block[i] + "\n";
    }
    istringstream f(text);

    if ( strcasecmp(key,"GEOMETRY") == 0 )
    {
      f >> word;
      if ( strcasecmp(word,"XYZ") == 0 )
      {
        f >> word;
        ResolveInputPath(word,path);
        if (!ifstream(path).good()) { cerr << "INPUT ERROR: cannot read the geometry file [" << path << "]." << endl; input_valid=false; break; }
        sys->mol->ReadXYZ(path);
      }
      else
      {
        f >> word2;
        ResolveInputPath(word2,path);
        if (!ifstream(path).good()) { cerr << "INPUT ERROR: cannot read the geometry file [" << path << "]." << endl; input_valid=false; break; }
        sys->ReadFile(path,word);
      }

      // Default neutral electronic occupation.  User GAS lines below may
      // override this after geometry is known.
      int nalpha,nbeta,nelec;
      nelec = qm->sys->mol->NumberOfElectronsForNeutral();
      nbeta = nelec/2;
      nalpha = nelec - nbeta;
      qm->ChangeNumber( double(nalpha) , ELECTRON, ALPHA);
      qm->ChangeNumber( double(nbeta) , ELECTRON, BETA);
    }
    else if (strcasecmp(key,"QUANTUM_HYDROGENS")==0)
    {
      string line,token;
      getline(f,line);
      istringstream fields(line);
      vector<string> selectors;
      while (fields>>token) selectors.push_back(token);
      if (!sys->SetQuantumHydrogens(selectors))
      {
        cerr << "INPUT ERROR: QUANTUM_HYDROGENS requires ALL, NONE, or a unique list of H labels/one-based indices." << endl;
        input_valid=false; break;
      }
    }
    else if (strcasecmp(key,"HYDROGEN_WAVEFUNCTION")==0)
    {
      if (!(f>>word) || !sys->SetHydrogenWavefunction(word))
      {
        cerr << "INPUT ERROR: HYDROGEN_WAVEFUNCTION must be HARTREE_PRODUCT or SLATER_LOCAL." << endl;
        input_valid=false; break;
      }
    }
    else if (strcasecmp(key,"PROTON_BASIS_PLACEMENT")==0 ||
             strcasecmp(key,"PROTON_FIXED_TEMPLATE")==0)
    {
      if (!(f>>word)) { input_valid=false; break; }
      const bool valid=(strcasecmp(key,"PROTON_BASIS_PLACEMENT")==0)
        ? sys->SetProtonBasisPlacement(word)
        : sys->SetProtonFixedTemplate(word);
      if (!valid)
      {
        cerr << "INPUT ERROR: invalid " << key << " value " << word
             << ". Expected placement LEGACY_PROTON_CENTER|FIXED_PROTON_H or template N." << endl;
        input_valid=false; break;
      }
    }
    else if ( strcasecmp(key,"BASIS") == 0 )
    {
      f >> word;
      type = TypeWordToNumber(word);
      if (type<0) { input_valid=false; break; }
      f >> word2;
      qm->ChangeBasis(word2,type);
    }
    else if ((strcasecmp(key,"AUX_BASIS") == 0) ||
             (strcasecmp(key,"AUXILIARY_BASIS") == 0) ||
             (strcasecmp(key,"AUXBASIS") == 0))
    {
      f >> word;
      qm->sys->SetAuxiliaryBasis(word);
    }
    else if ((strcasecmp(key,"AUX_METRIC_THRESHOLD") == 0) ||
             (strcasecmp(key,"AUXILIARY_METRIC_THRESHOLD") == 0) ||
             (strcasecmp(key,"AUXMETRICTOLERANCE") == 0) ||
             (strcasecmp(key,"LINEAR_DEPENDENCE_TOLERANCE") == 0))
    {
      double tol;
      f >> tol;
      qm->sys->SetAuxiliaryMetricThreshold(tol);
    }
    else if ((strcasecmp(key,"SOLVER") == 0) ||
             (strcasecmp(key,"G_MATRIX_SOLVER") == 0) ||
             (strcasecmp(key,"G_SOLVER") == 0))
    {
      f >> word;
      if (!qm->sys->SetGMatrixSolver(word))
      {
        cerr << "INPUT ERROR: SOLVER must be AUTO, CHOLESKY, EVD or SVD." << endl;
        input_valid=false; break;
      }
    }
    else if ((strcasecmp(key,"G_THRESHOLD") == 0) ||
             (strcasecmp(key,"G_MATRIX_THRESHOLD") == 0))
    {
      double tol;
      f >> tol;
      qm->sys->SetGThreshold(tol);
    }
    else if ((strcasecmp(key,"CERTIFY_SOLVER") == 0) ||
             (strcasecmp(key,"CERTIFY_G_SOLVER") == 0))
    {
      f >> word;
      const bool on=(strcasecmp(word,"YES")==0 || strcasecmp(word,"ON")==0 ||
                     strcasecmp(word,"TRUE")==0 || strcasecmp(word,"1")==0);
      qm->sys->SetCertifyGSolver(on);
    }
    else if ((strcasecmp(key,"EPC") == 0) ||
             (strcasecmp(key,"EPC_FUNCTIONAL") == 0))
    {
      f >> word;
      qm->SetEPCFunctional(word);
    }
    else if (strcasecmp(key,"GRID")==0)
    {
      int radial,angular;
      char separator;
      if (!(f>>radial>>separator>>angular) || separator!='x' ||
          !qm->SetGridConfig(radial,angular,qm->grid_block_size))
      {
        cerr << "INPUT ERROR: GRID must be 75x302, 99x590 or 150x974." << endl;
        input_valid=false; break;
      }
    }
    else if (strcasecmp(key,"GRID_BLOCK_SIZE")==0)
    {
      int block;
      if (!(f>>block) || !qm->SetGridConfig(qm->grid_radial,qm->grid_angular,block))
      {
        cerr << "INPUT ERROR: GRID_BLOCK_SIZE must be 64, 128 or 256." << endl;
        input_valid=false; break;
      }
    }
    else if (strcasecmp(key,"GRID_RADIAL")==0)
    {
      f >> word; grid_radial_set=true;
      if (strcasecmp(word,"EULER-MACLAURIN")==0) qm->grid_euler=true;
      else if (strcasecmp(word,"TSKGC")==0) qm->grid_euler=false;
      else
      {
        cerr << "INPUT ERROR: GRID_RADIAL must be TSKGC or EULER-MACLAURIN." << endl;
        input_valid=false; break;
      }
    }
    else if ( strcasecmp(key,"GAS") == 0 )
    {
      f >> word;
      type = TypeWordToNumber(word);
      if (type<0) { input_valid=false; break; }
      f >> word2;
      spin = SpinWordToNumber(word2);
      if (spin<0) { input_valid=false; break; }
      double n;
      if (!(f >> n))
      {
        cerr << "INPUT ERROR: GAS " << word << " " << word2 << " requires a numeric occupation." << endl;
        input_valid=false; break;
      }
      qm->ChangeNumber(n,type,spin);
    }
    else if (( strcasecmp(key,"SCF") == 0 ) ||
             ( strcasecmp(key,"METHOD") == 0 ))
    {
      f >> word;
      qm->scf->ChangeMethod(word);
    }
    else if (strcasecmp(key,"REFERENCE") == 0 ||
             strcasecmp(key,"HF_REFERENCE") == 0 ||
             strcasecmp(key,"MP2_REFERENCE") == 0)
    {
      f >> word;
      if (!qm->scf->SetReferenceMode(word))
      {
        cerr << "INPUT ERROR: REFERENCE must be R, U, ROKS (ROHF) or AUTO (AUTO is legacy-only when MP2 is off)." << endl;
        input_valid=false; break;
      }
    }
    else if (strcasecmp(key,"MP2") == 0)
    {
      f >> word;
      qm->mppt->SetEnabled(strcasecmp(word,"ON")==0 || strcasecmp(word,"TRUE")==0 ||
                           strcasecmp(word,"YES")==0 || strcmp(word,"1")==0);
    }
    else if (strcasecmp(key,"MP2_CORE") == 0 || strcasecmp(key,"MP2_CORE_POLICY") == 0)
    {
      f >> word;
      if (strcasecmp(word,"ALL_ELECTRONS")==0 || strcasecmp(word,"ALL")==0)
        qm->mppt->SetFrozenCore(false);
      else if (strcasecmp(word,"FROZEN_CORE")==0 || strcasecmp(word,"FROZEN")==0)
        qm->mppt->SetFrozenCore(true);
      else { cerr << "INPUT ERROR: MP2_CORE must be ALL_ELECTRONS or FROZEN_CORE." << endl; input_valid=false; break; }
    }
    else if (strcasecmp(key,"MP2_RUN_AS_DIAGNOSTIC") == 0 ||
             strcasecmp(key,"RUN_AS_DIAGNOSTIC") == 0)
    {
      f >> word;
      qm->mppt->SetRunAsDiagnostic(strcasecmp(word,"ON")==0 || strcasecmp(word,"TRUE")==0 ||
                                   strcasecmp(word,"YES")==0 || strcmp(word,"1")==0);
    }
    else if (strcasecmp(key,"MP2_CONTACT") == 0)
    {
      f >> word;
      if (strcasecmp(word,"BOTH")==0) qm->mppt->SetContacts(true,true);
      else if (strcasecmp(word,"ELECTRON")==0) qm->mppt->SetContacts(true,false);
      else if (strcasecmp(word,"PROTON")==0) qm->mppt->SetContacts(false,true);
      else if (strcasecmp(word,"NONE")==0 || strcasecmp(word,"OFF")==0) qm->mppt->SetContacts(false,false);
      else { cerr << "INPUT ERROR: MP2_CONTACT must be BOTH, ELECTRON, PROTON or NONE." << endl; input_valid=false; break; }
    }
    else if (strncasecmp(key,"MP2_",4)==0 &&
             (strcasecmp(key,"MP2_DENOMINATOR_ZERO")==0 ||
              strcasecmp(key,"MP2_DENOMINATOR_WARNING")==0 ||
              strcasecmp(key,"MP2_AMPLITUDE_WARNING")==0 ||
              strcasecmp(key,"MP2_AMPLITUDE_NONPERTURBATIVE")==0 ||
              strcasecmp(key,"MP2_AMPLITUDE_EXPORT")==0 ||
              strcasecmp(key,"MP2_SECTOR_SUM_TOLERANCE")==0 ||
              strcasecmp(key,"MP2_COUNTING_TOLERANCE")==0 ||
              strcasecmp(key,"MP2_SPIN_TOLERANCE")==0 ||
              strcasecmp(key,"MP2_CONTACT_TOLERANCE")==0 ||
              strcasecmp(key,"MP2_MEMORY_MB")==0))
    {
      double value; f >> value;
      if (!qm->mppt->SetThreshold(key+4,value))
      { cerr << "INPUT ERROR: invalid MP2 threshold " << key << "." << endl; input_valid=false; break; }
    }
    else if (strcasecmp(key,"MP2_MAXIMUM_EXPORT_ROWS") == 0)
    {
      long long value; f >> value;
      if (value<=0) { cerr << "INPUT ERROR: MP2_MAXIMUM_EXPORT_ROWS must be positive." << endl; input_valid=false; break; }
      qm->mppt->SetMaximumExportRows(value);
    }
    else if ( strcasecmp(key,"LEVEL_SHIFT") == 0 )
    {
      double x=-1.0; f >> x;
      if (!(x>=0.0)) { cerr << "INPUT ERROR: LEVEL_SHIFT needs a value >= 0 (Eh)" << endl; input_valid=false; break; }
      qm->scf->level_shift=x;
    }
    else if ( strcasecmp(key,"SMEAR") == 0 )
    {
      f >> word;
      char *end=0;
      const double x=strcasecmp(word,"OFF")==0 ? 0.0 : strtod(word,&end);
      if (!(x>=0.0) || (end && *end)) { cerr << "INPUT ERROR: SMEAR needs a window in Eh or OFF" << endl; input_valid=false; break; }
      qm->scf->smear_width=x;
    }
    else if ( strcasecmp(key,"SCF_RESCUE") == 0 )
    {
      f >> word;
      qm->scf->rescue=strcasecmp(word,"OFF")!=0 && strcasecmp(word,"FALSE")!=0 && strcmp(word,"0")!=0;
    }
    else if ( strcasecmp(key,"SCF_STABILITY") == 0 )
    {
      f >> word;
      const int mode=strcasecmp(word,"OFF")==0 ? 0 : strcasecmp(word,"CHECK")==0 ? 1 : strcasecmp(word,"FOLLOW")==0 ? 2 : -1;
      if (mode<0) { cerr << "INPUT ERROR: SCF_STABILITY is OFF, CHECK or FOLLOW" << endl; input_valid=false; break; }
      qm->scf->stability=mode;
    }
    else if ( strcasecmp(key,"PROTON_REFERENCE") == 0 )
    {
      f >> word;
      if (strcasecmp(word,"U")!=0 && strcasecmp(word,"ROKS")!=0) { cerr << "INPUT ERROR: PROTON_REFERENCE is U or ROKS" << endl; input_valid=false; break; }
      qm->scf->proton_roks=strcasecmp(word,"ROKS")==0;
    }
    else if ( strcasecmp(key,"SCF_STABILITY_EVERY") == 0 )
    {
      int n=-1; f >> n;
      if (n<0) { cerr << "INPUT ERROR: SCF_STABILITY_EVERY needs a number of cycles >= 0" << endl; input_valid=false; break; }
      qm->scf->stability_every=n;
    }
    else if (strcasecmp(key,"LAYER_EVERY") == 0)
    {   // redraw of the 3D layers during an SCF: only the GUI reads it
      int n;if(!(f>>n)||n<0||n>999){cerr<<"INPUT ERROR: LAYER_EVERY must be in [0,999] cycles."<<endl;input_valid=false;break;}
    }
    else if ( strcasecmp(key,"MIXING") == 0 )
    {
      double mix;
      f >> mix;
      qm->scf->SetMixing(mix);
    }
    else if ( strcasecmp(key,"TOLERANCE") == 0 )
    {
      double tol;
      f >> tol;
      qm->scf->SetTolerance(tol);
    }
    else if(strcasecmp(key,"SCF_STAGNATION")==0) {
      int n;if(!(f>>n)||n<0||n>100000){input_valid=false;break;}
      qm->scf->SetStagnation(n);
    }
    else if(strcasecmp(key,"SCF_STREAK")==0) {
      int n;if(!(f>>n)||n<1||n>1000){input_valid=false;break;}
      qm->scf->SetStreak(n);
    }
    else if(strcasecmp(key,"ORTHONORMALITY_TOLERANCE")==0||strcasecmp(key,"IDEMPOTENCY_TOLERANCE")==0||
            strcasecmp(key,"SYMMETRY_TOLERANCE")==0) {
      double x;if(!(f>>x)||!(x>0)||x>1e-2){input_valid=false;break;}
      SCF* s=qm->scf;
      (strcasecmp(key,"ORTHONORMALITY_TOLERANCE")==0?s->orthonormality_tolerance:strcasecmp(key,"IDEMPOTENCY_TOLERANCE")==0?s->idempotency_tolerance:s->symmetry_tolerance)=x;
    }
    else if(strcasecmp(key,"MATRIX_DIAGNOSTICS")==0) {
      string mode;if(!(f>>mode)){input_valid=false;break;}
      if(strcasecmp(mode.c_str(),"CYCLE")==0) qm->scf->matrix_per_cycle=true;
      else if(strcasecmp(mode.c_str(),"FINAL")==0) qm->scf->matrix_per_cycle=false;
      else {input_valid=false;break;}
    }
    else if(strcasecmp(key,"SPIN_CONTAMINATION_TOLERANCE")==0) { // a deviation in units of S(S+1), not a matrix error
      double x;if(!(f>>x)||!(x>0)||x>10){input_valid=false;break;}
      qm->scf->spin_contamination_tolerance=x;
    }
    else if ((strcasecmp(key,"DENSITY_TOLERANCE") == 0) ||
             (strcasecmp(key,"DENSITYTOLERANCE") == 0))
    {
      double tol;
      f >> tol;
      qm->scf->SetDensityTolerance(tol);
    }
    else if ((strcasecmp(key,"RESIDUAL_TOLERANCE") == 0) ||
             (strcasecmp(key,"RESIDUALTOLERANCE") == 0))
    {
      double tol;
      f >> tol;
      qm->scf->SetResidualTolerance(tol);
    }
    else if ((strcasecmp(key,"FIT_TOLERANCE") == 0) ||
             (strcasecmp(key,"FITTOLERANCE") == 0))
    {
      double tol; f >> tol; qm->scf->SetFitTolerance(tol);
    }
    else if ((strcasecmp(key,"MINMAX_TOLERANCE") == 0) ||
             (strcasecmp(key,"M_TOLERANCE") == 0) ||
             (strcasecmp(key,"MINMAXTOLERANCE") == 0))
    {
      double tol; f >> tol; qm->scf->SetMinMaxTolerance(tol);
    }
    else if ((strcasecmp(key,"DAMPING") == 0) ||
             (strcasecmp(key,"FOCK_DAMPING") == 0))
    {
      f >> word;
      qm->scf->SetFockDamping(strcasecmp(word,"OFF")!=0 &&
                              strcasecmp(word,"FALSE")!=0 && strcmp(word,"0")!=0);
    }
    else if (strcasecmp(key,"DIIS") == 0)
    {
      f >> word;
      qm->scf->SetDIIS(strcasecmp(word,"OFF")!=0 && strcasecmp(word,"FALSE")!=0 && strcmp(word,"0")!=0);
    }
    else if ((strcasecmp(key,"DIIS_START") == 0) ||
             (strcasecmp(key,"DIISSTART") == 0))
    {
      int n; f >> n; qm->scf->SetDIISStart(n);
    }
    else if ((strcasecmp(key,"DIIS_SIZE") == 0) ||
             (strcasecmp(key,"DIISSIZE") == 0))
    {
      int n; f >> n; qm->scf->SetDIISSize(n);
    }
    else if (strcasecmp(key,"SCREENING") == 0)
    {
      f >> word;
      qm->scf->SetScreening(strcasecmp(word,"OFF")!=0 && strcasecmp(word,"FALSE")!=0 && strcmp(word,"0")!=0,
                            qm->scf->ScreeningTolerance());
    }
    else if ((strcasecmp(key,"SCREENING_TOLERANCE") == 0) ||
             (strcasecmp(key,"SCREENINGTOLERANCE") == 0))
    {
      double tol; f >> tol; qm->scf->SetScreening(true,tol);
    }
    else if ((strcasecmp(key,"PARALLEL_INTEGRALS") == 0) ||
             (strcasecmp(key,"PARALLELINTEGRALS") == 0))
    {
      f >> word;
      qm->scf->SetParallelIntegrals(strcasecmp(word,"OFF")!=0 && strcasecmp(word,"FALSE")!=0 && strcmp(word,"0")!=0);
    }
    else if ((strcasecmp(key,"PROTON_EXACT_EXCHANGE") == 0) ||
             (strcasecmp(key,"PROTONEXACTEXCHANGE") == 0))
    {
      f >> word;
      qm->scf->SetProtonExactExchange(strcasecmp(word,"OFF")!=0 &&
                                      strcasecmp(word,"FALSE")!=0 &&
                                      strcmp(word,"0")!=0);
    }
    else if (strcasecmp(key,"PROTON_X") == 0 ||
             strcasecmp(key,"PROTON_EXCHANGE") == 0)
    {
      f >> word;
      if (!qm->scf->SetProtonExchangeModel(word))
      {
        cerr << "INPUT ERROR: PROTON_X must be LDA_DIRAC, EXACT or NONE." << endl;
        input_valid=false;
        return;
      }
    }
    else if (strcasecmp(key,"PROTON_C") == 0 ||
             strcasecmp(key,"PROTON_CORRELATION") == 0)
    {
      f >> word;
      if (!qm->scf->SetProtonCorrelationModel(word))
      {
        cerr << "INPUT ERROR: only PROTON_C NONE is implemented; proton VWN is not physically enabled." << endl;
        input_valid=false;
        return;
      }
    }
    else if ((strcasecmp(key,"MAX_CYCLES") == 0) ||
             (strcasecmp(key,"MAXCYCLES") == 0))
    {
      int n;
      f >> n;
      qm->scf->SetMaxCycles(n);
    }
    else if (strcasecmp(key,"MERMIN") == 0)
    {
      f >> word;
      qm->scf->SetMermin(strcasecmp(word,"OFF")!=0 &&
                         strcasecmp(word,"FALSE")!=0 && strcmp(word,"0")!=0);
    }
    else if (strcasecmp(key,"TEMPERATURE") == 0)
    {
      double value; f >> value; qm->scf->SetMerminTemperature(value);
    }
    else if ((strcasecmp(key,"MERMIN_ENSEMBLE") == 0) ||
             (strcasecmp(key,"ENSEMBLE") == 0))
    {
      f >> word;
      if (strcasecmp(word,"CANONICO")==0 || strcasecmp(word,"STRICT_CANONICAL")==0)
      {
        cerr << "INPUT ERROR: CANONICO (strict fixed-N partition-function ensemble) "
             << "is reserved but not implemented in this version. Use CANON_FD or MACROCANON." << endl;
        input_valid=false;
        return;
      }
      qm->scf->SetMerminEnsemble(word);
    }
    else if ((strcasecmp(key,"SPIN_CONSTRAINT") == 0) ||
             (strcasecmp(key,"MAGNETIZATION") == 0))
    {
      f >> word; qm->scf->SetMerminSpinConstraint(word);
    }
    else if ((strcasecmp(key,"CHEMICAL_POTENTIAL") == 0) ||
             (strcasecmp(key,"MERMIN_MU") == 0))
    {
      double mua,mub; f >> mua;
      if (!(f >> mub)) { f.clear(); mub=mua; }
      qm->scf->SetMerminChemicalPotential(mua,mub);
    }
    else if ((strcasecmp(key,"MU_TOLERANCE") == 0) ||
             (strcasecmp(key,"MERMIN_MU_TOLERANCE") == 0))
    {
      double value; f >> value; qm->scf->SetMerminMuTolerance(value);
    }
    else if ((strcasecmp(key,"PARTICLE_TOLERANCE") == 0) ||
             (strcasecmp(key,"MERMIN_PARTICLE_TOLERANCE") == 0))
    {
      double value; f >> value; qm->scf->SetMerminParticleTolerance(value);
    }
    else if ((strcasecmp(key,"RTADFT") == 0) ||
             (strcasecmp(key,"REAL_TIME_ADFT") == 0))
    {
      f >> word;
      rt_requested=(strcasecmp(word,"OFF")!=0 && strcasecmp(word,"FALSE")!=0 && strcmp(word,"0")!=0);
    }
    else if ((strcasecmp(key,"RT_STEPS") == 0) ||
             (strcasecmp(key,"RT_NSTEPS") == 0))
    {
      f >> rt_steps; if (rt_steps>0) rt_requested=true;
    }
    else if ((strcasecmp(key,"RT_TIMESTEP_AS") == 0) ||
             (strcasecmp(key,"RT_DT_AS") == 0))
    {
      f >> rt_timestep_as;
    }
    else if ((strcasecmp(key,"RT_INNER_MAX") == 0) ||
             (strcasecmp(key,"RT_MAX_INNER") == 0))
    {
      f >> rt_inner_max;
    }
    else if ((strcasecmp(key,"RT_FOCK_TOLERANCE") == 0) ||
             (strcasecmp(key,"RT_MIDPOINT_TOLERANCE") == 0))
    {
      f >> rt_fock_tolerance;
    }
    else if (strcasecmp(key,"RT_ENERGY_TOLERANCE") == 0)
    {
      f >> rt_energy_tolerance;
    }
    else if (strcasecmp(key,"RT_PROPAGATOR") == 0)
    {
      f >> word;
      if (!(strcasecmp(word,"MAGNUS2")==0 || strcasecmp(word,"MAGNUS")==0 ||
            strcasecmp(word,"MAGNUS2-MIDPOINT-PC")==0 || strcasecmp(word,"MIDPOINT")==0))
      {
        cerr << "INPUT ERROR: RT_PROPAGATOR " << word
             << " is not available in this version. Use MAGNUS2." << endl;
        input_valid=false;
        return;
      }
    }
    else if (strcasecmp(key,"RT_FIELD") == 0)
    {
      f >> word;
      strncpy(rt_field_type,word,MAXSTR-1); rt_field_type[MAXSTR-1]='\0';
      if (strcasecmp(word,"NONE")==0)
      {
        rt_field_amplitude[0]=rt_field_amplitude[1]=rt_field_amplitude[2]=0.0;
      }
      else if (strcasecmp(word,"KICK")==0)
      {
        f >> rt_field_amplitude[0] >> rt_field_amplitude[1] >> rt_field_amplitude[2];
      }
      else if (strcasecmp(word,"GAUSSIAN")==0)
      {
        f >> rt_field_amplitude[0] >> rt_field_amplitude[1] >> rt_field_amplitude[2]
          >> rt_gaussian_center_as >> rt_gaussian_sigma_as >> rt_gaussian_omega_au;
      }
    }
    else if (strcasecmp(key,"GRADIENT") == 0)
    {
      gradient_requested=true;
      f >> word;
      if (strcasecmp(word,"ANALYTICAL")!=0)
      {
        cerr << "INPUT ERROR: only GRADIENT ANALYTICAL is supported." << endl;
        input_valid=false; break;
      }
    }
    else if(strcasecmp(key,"FREQUENCY")==0) {
      string v;if(!(f>>v)||(strcasecmp(v.c_str(),"ON")!=0&&strcasecmp(v.c_str(),"OFF")!=0)){input_valid=false;break;}
      freq_requested=strcasecmp(v.c_str(),"ON")==0;
    }
    else if(strcasecmp(key,"RAMAN")==0) {
      string v;f>>v;
      if(strcasecmp(v.c_str(),"ON")==0||strcasecmp(v.c_str(),"FF")==0) raman=2;
      else if(strcasecmp(v.c_str(),"ADPT")==0) raman=1;
      else if(strcasecmp(v.c_str(),"OFF")==0) raman=0;
      else{cerr<<"INPUT ERROR: RAMAN must be ON, FF, ADPT or OFF."<<endl;input_valid=false;break;}
    }
    else if(strcasecmp(key,"FREQ_STEP")==0) {
      if(!(f>>freq_step)||!(freq_step>0)||freq_step>0.5){cerr<<"INPUT ERROR: FREQ_STEP must be in (0,0.5] angstrom."<<endl;input_valid=false;break;}
    }
    else if(strcasecmp(key,"NMR")==0) {
      string v;if(!(f>>v)||(strcasecmp(v.c_str(),"ON")!=0&&strcasecmp(v.c_str(),"OFF")!=0)){input_valid=false;break;}
      nmr_requested=strcasecmp(v.c_str(),"ON")==0;
    }
    else if(strcasecmp(key,"THERMO")==0) {
      string v;if(!(f>>v)||(strcasecmp(v.c_str(),"ON")!=0&&strcasecmp(v.c_str(),"OFF")!=0)){input_valid=false;break;}
      thermo_requested=strcasecmp(v.c_str(),"ON")==0;
    }
    else if(strcasecmp(key,"THERMO_T")==0) {
      if(!(f>>thermo_t)||!(thermo_t>0)){cerr<<"INPUT ERROR: THERMO_T must be > 0 (K)."<<endl;input_valid=false;break;}
    }
    else if(strcasecmp(key,"THERMO_P")==0) {
      if(!(f>>thermo_p)||!(thermo_p>0)){cerr<<"INPUT ERROR: THERMO_P must be > 0 (bar)."<<endl;input_valid=false;break;}
    }
    else if(strcasecmp(key,"THERMO_SIGMA")==0) {
      if(!(f>>thermo_sigma)||thermo_sigma<0||thermo_sigma>60){cerr<<"INPUT ERROR: THERMO_SIGMA must be an integer in [0,60] (0: automatic)."<<endl;input_valid=false;break;}
    }
    else if(strcasecmp(key,"THERMO_TMIN")==0) {
      if(!(f>>thermo_tmin)||!(thermo_tmin>=0)){cerr<<"INPUT ERROR: THERMO_TMIN must be >= 0 (K)."<<endl;input_valid=false;break;}
    }
    else if(strcasecmp(key,"THERMO_TMAX")==0) {
      if(!(f>>thermo_tmax)||!(thermo_tmax>0)){cerr<<"INPUT ERROR: THERMO_TMAX must be > 0 (K)."<<endl;input_valid=false;break;}
    }
    else if(strcasecmp(key,"THERMO_TSTEP")==0) {
      if(!(f>>thermo_tstep)||!(thermo_tstep>0)){cerr<<"INPUT ERROR: THERMO_TSTEP must be > 0 (K)."<<endl;input_valid=false;break;}
    }
    else if(strcasecmp(key,"THERMO_OMEGA0")==0) {
      if(!(f>>thermo_omega0)||!(thermo_omega0>0)){cerr<<"INPUT ERROR: THERMO_OMEGA0 must be > 0 (cm-1)."<<endl;input_valid=false;break;}
    }
    else if(strcasecmp(key,"FREQ_MAX_FORCE")==0) {
      if(!(f>>freq_max_force)||!(freq_max_force>0)){cerr<<"INPUT ERROR: FREQ_MAX_FORCE must be > 0 (Eh/bohr)."<<endl;input_valid=false;break;}
    }
    else if(strcasecmp(key,"FREQ_RETRY")==0) {
      if(!(f>>freq_retry)||freq_retry<0||freq_retry>20){cerr<<"INPUT ERROR: FREQ_RETRY must be an integer in [0,20]."<<endl;input_valid=false;break;}
    }
    else if(strcasecmp(key,"FREQ_FIX")==0) {   // one-based atoms, comma separated, or NONE
      string v;if(!(f>>v)){input_valid=false;break;}
      freq_fix.clear();bool ok=true;stringstream ss(v);string t;
      while(getline(ss,t,',')){
        if(strcasecmp(t.c_str(),"NONE")==0)continue;
        char* e;long n=strtol(t.c_str(),&e,10);if(t.empty()||*e||n<1)ok=false;else freq_fix.push_back(int(n)-1);
      }
      if(!ok){cerr<<"INPUT ERROR: FREQ_FIX takes one-based atom numbers, comma separated, or NONE."<<endl;input_valid=false;break;}
    }
    else if(strcasecmp(key,"STATIC_ANALYSIS")==0) {
      string enabled;f>>enabled;
      static_requested=(strcasecmp(enabled.c_str(),"ON")==0);
      if(!static_requested && strcasecmp(enabled.c_str(),"OFF")!=0){input_valid=false;break;}
    }
    else if(strcasecmp(key,"STATIC_ORIGIN")==0) {
      if(!(f>>static_origin)||static_origin<1){input_valid=false;break;}--static_origin;
    }
    else if(strcasecmp(key,"ANGULAR_CLUSTERS")==0) {
      string v;if(!(f>>v)||(strcasecmp(v.c_str(),"ON")!=0&&strcasecmp(v.c_str(),"OFF")!=0)){input_valid=false;break;}
      cluster_options.enabled=strcasecmp(v.c_str(),"ON")==0;
    }
    else if(strcasecmp(key,"ANGULAR_CLUSTER_FRACTIONS")==0) { // comma-separated fractions of the maximum density, e.g. 0.9,0.5,0.2
      string v;if(!(f>>v)){input_valid=false;break;}
      vector<double> list;stringstream ss(v);string item;
      while(getline(ss,item,',')){char* end=0;double x=strtod(item.c_str(),&end);if(item.empty()||*end||x<1e-3||x>1){list.clear();break;}list.push_back(x);}
      if(list.empty()){input_valid=false;break;}
      sort(list.begin(),list.end(),greater<double>());
      if(adjacent_find(list.begin(),list.end())!=list.end()){input_valid=false;break;}cluster_options.fractions=list;
    }
    else if(strcasecmp(key,"ANGULAR_CLUSTER_MESH")==0) {
      if(!(f>>cluster_options.mesh)||!(cluster_options.mesh>=0.04)||cluster_options.mesh>1){input_valid=false;break;}
    }
    else if(strcasecmp(key,"ANGULAR_CLUSTER_TOL")==0) {
      if(!(f>>cluster_options.tolerance)||!(cluster_options.tolerance>0)){input_valid=false;break;}
    }
    else if(strcasecmp(key,"ANGULAR_GRID_TOL")==0) {
      if(!(f>>angular_grid_tol)||!(angular_grid_tol>0)){input_valid=false;break;}
    }
    else if(strcasecmp(key,"DELTA_SCF")==0) {
      string v;if(!(f>>v)||(strcasecmp(v.c_str(),"ON")!=0&&strcasecmp(v.c_str(),"OFF")!=0)){input_valid=false;break;}
      delta_scf=strcasecmp(v.c_str(),"ON")==0;
    }
    else if(strcasecmp(key,"DELTA_SCF_PROCESS")==0) {
      string v;if(!(f>>v)||(strcasecmp(v.c_str(),"ADD")!=0&&strcasecmp(v.c_str(),"REMOVE")!=0)){input_valid=false;break;}
      delta_add=strcasecmp(v.c_str(),"ADD")==0;
    }
    else if(strcasecmp(key,"DELTA_SCF_SPIN")==0) {
      string v;if(!(f>>v)){input_valid=false;break;}
      if(strcasecmp(v.c_str(),"ALPHA")==0)delta_spin=0;else if(strcasecmp(v.c_str(),"BETA")==0)delta_spin=1;
      else if(strcasecmp(v.c_str(),"BOTH")==0)delta_spin=2;else{input_valid=false;break;}
    }
    else if(strcasecmp(key,"SAVE_ALL")==0||strcasecmp(key,"SAVE_ALL_ZIP")==0) {
      string v;if(!(f>>v)||(strcasecmp(v.c_str(),"ON")!=0&&strcasecmp(v.c_str(),"OFF")!=0)){input_valid=false;break;}
      (strcasecmp(key,"SAVE_ALL")==0?save_all:save_all_zip)=strcasecmp(v.c_str(),"ON")==0;
    }
    else if(strcasecmp(key,"ADPT")==0) {
      string v;if(!(f>>v)){input_valid=false;break;}
      adpt_requested=(strcasecmp(v.c_str(),"ON")==0||strcasecmp(v.c_str(),"TRUE")==0||strcasecmp(v.c_str(),"YES")==0||v=="1");
    }
    else if(strcasecmp(key,"ADPT_POLARIZABILITY")==0) {
      string v;if(!(f>>v)){input_valid=false;break;}
      adpt_polar=(strcasecmp(v.c_str(),"ON")==0||strcasecmp(v.c_str(),"TRUE")==0||strcasecmp(v.c_str(),"YES")==0||v=="1");
    }
    else if(strcasecmp(key,"ADPT_KERNEL_RHO_MIN")==0) {
      if(!(f>>qm->sys->adpt_kernel_rho_min)||qm->sys->adpt_kernel_rho_min<0.0){input_valid=false;break;}
    }
    else if(strcasecmp(key,"ADPT_SPECIES")==0) {
      string v;if(!(f>>v)){input_valid=false;break;}
      adpt_type=TypeWordToNumber(v);if(adpt_type<0){input_valid=false;break;}
    }
    else if(strcasecmp(key,"ADPT_SPIN")==0) {
      string v;if(!(f>>v)){input_valid=false;break;}
      if(strcasecmp(v.c_str(),"ALPHA")==0)adpt_spin=0;else if(strcasecmp(v.c_str(),"BETA")==0)adpt_spin=1;else{input_valid=false;break;}
    }
    else if(strcasecmp(key,"ADPT_ORBITALS")==0) {   // HOMO,LUMO or one-based orbital numbers, comma separated
      string v;if(!(f>>v)){input_valid=false;break;}
      bool ok=true;stringstream ss(v);string t;
      while(getline(ss,t,',')){
        if(strcasecmp(t.c_str(),"HOMO")==0||strcasecmp(t.c_str(),"LUMO")==0)continue;
        char* e;long n=strtol(t.c_str(),&e,10);if(t.empty()||*e||n<1)ok=false;
      }
      if(!ok){cerr<<"INPUT ERROR: ADPT_ORBITALS takes HOMO, LUMO or one-based orbital numbers, comma separated."<<endl;input_valid=false;break;}
      adpt_orbitals=v;
    }
    else if(strncasecmp(key,"TD_",3)==0 || strcasecmp(key,"TDDFT")==0) {
      string v;if(!(f>>v)){input_valid=false;break;}
      TDOptions &td=tddft_options;
      auto is=[&](const char* w){ return strcasecmp(v.c_str(),w)==0; };
      auto real=[&](double &x){ char* e;x=strtod(v.c_str(),&e);return !*e && x>0.0; };
      auto whole=[&](int &x){ char* e;long n=strtol(v.c_str(),&e,10);x=n;return !*e && n>0 && n<1000000; };
      bool ok=true;
      if(strcasecmp(key,"TDDFT")==0) tddft_requested=is("ON")||is("TRUE")||is("YES")||is("1");
      else if(strcasecmp(key,"TD_APPROX")==0) { td.tda=is("TDA"); ok=td.tda||is("CASIDA"); }
      else if(strcasecmp(key,"TD_SPIN")==0) { td.triplet=is("TRIPLET"); ok=td.triplet||is("SINGLET"); }
      else if(strcasecmp(key,"TD_NSTATES")==0) ok=whole(td.nstates);
      else if(strcasecmp(key,"TD_MAX_ITER")==0) ok=whole(td.max_iter);
      else if(strcasecmp(key,"TD_TOLERANCE")==0) ok=real(td.tolerance);
      else if(strcasecmp(key,"TD_ORTHO_TOL")==0) ok=real(td.ortho_tol);
      else if(strcasecmp(key,"TD_ALPHA_TOL")==0) ok=real(td.alpha_tol);
      else ok=false;
      if(!ok){cerr<<"INPUT ERROR: invalid TD-DFT setting "<<key<<" "<<v<<endl;input_valid=false;break;}
    }
    else if(strcasecmp(key,"DIAGONAL_G1PP")==0) {
      string v;if(!(f>>v)||(strcasecmp(v.c_str(),"ON")!=0&&strcasecmp(v.c_str(),"OFF")!=0)){input_valid=false;break;}
      diagonal_g1pp=strcasecmp(v.c_str(),"ON")==0;
    }
    else if(strcasecmp(key,"DIAGONAL_G1PP_METHOD")==0) {
      string v;if(!(f>>v)){input_valid=false;break;}
      for(char& c:v)c=toupper(c);
      if(v!="G1PP-1"&&v!="G1PP-2"&&v!="G1PP-P3"&&v!="G1PP-3"&&v!="G1PP-P4"){input_valid=false;break;}
      diagonal_method=v;
    }
    else if(strcasecmp(key,"DIAGONAL_G1PP_SPIN")==0) {
      string v;if(!(f>>v)){input_valid=false;break;}
      if(strcasecmp(v.c_str(),"ALPHA")==0)diagonal_spin=0;else if(strcasecmp(v.c_str(),"BETA")==0)diagonal_spin=1;else{input_valid=false;break;}
    }
    else if(strcasecmp(key,"DIAGONAL_G1PP_ORBITAL")==0) {
      string v;if(!(f>>v)){input_valid=false;break;}
      if(strcasecmp(v.c_str(),"HOMO")==0)diagonal_orbital=0;
      else{char* e;long n=strtol(v.c_str(),&e,10);if(*e||n<1){input_valid=false;break;}diagonal_orbital=(int)n;}
    }
    else if(strcasecmp(key,"ANGULAR_DEGENERACY_TOL")==0) {
      if(!(f>>angular_degeneracy_tol)||!(angular_degeneracy_tol>=0)||angular_degeneracy_tol>1){input_valid=false;break;}
    }
    else if(strcasecmp(key,"ANGULAR_LMAX")==0) {
      if(!(f>>angular_lmax)||angular_lmax<0||angular_lmax>4){input_valid=false;break;} // 4 = highest l of the spherical basis
    }
    else if (strcasecmp(key,"SCAN_DISTANCE")==0 || strcasecmp(key,"SCAN_ANGLE")==0 || strcasecmp(key,"SCAN_DIHEDRAL")==0)
    {
      ScanAxis a;
      a.kind=strcasecmp(key,"SCAN_DISTANCE")==0?ScanAxis::Distance:
             (strcasecmp(key,"SCAN_ANGLE")==0?ScanAxis::Angle:ScanAxis::Dihedral);
      for(int i=0;i<int(a.kind);++i) { int atom=0; f>>atom; a.atoms.push_back(atom-1); }
      f>>a.first>>a.last>>a.points;
      if(a.kind==ScanAxis::Distance) { a.first=AngstromToBohr(a.first); a.last=AngstromToBohr(a.last); }
      else { a.first=DegreeToRadian(a.first); a.last=DegreeToRadian(a.last); }
      string why;
      if(!f || !a.Valid(sys->mol->Natom(),why) || qm->scan->axes.size()>=2) {
        cerr<<"INPUT ERROR: invalid scan specification. "<<why<<endl; input_valid=false; break;
      }
      qm->scan->axes.push_back(a); opt_requested=true;
    }
    else if (strcasecmp(key,"OPT") == 0 || strcasecmp(key,"OPTIMIZE") == 0 ||
             strcasecmp(key,"OPTIMIZATION") == 0)
    {
      opt_requested=true;
      if (f >> word)
      {
        if (strcasecmp(word,"OFF")==0 || strcasecmp(word,"FALSE")==0 ||
            strcasecmp(word,"NO")==0) opt_requested=false;
      }
      else f.clear();
    }
    else if (strcasecmp(key,"OPT_MAX_CYCLES") == 0 ||
             strcasecmp(key,"OPT_MAXCYCLES") == 0)
    {
      f >> opt_max_cycles;
    }
    else if (strcasecmp(key,"OPT_STEP") == 0 ||
             strcasecmp(key,"OPT_INITIAL_STEP") == 0)
    {
      f >> opt_step;
    }
    else if (strcasecmp(key,"OPT_MAX_FORCE") == 0)
    {
      f >> opt_max_force;
    }
    else if (strcasecmp(key,"OPT_RMS_FORCE") == 0)
    {
      f >> opt_rms_force;
    }
    else if (strcasecmp(key,"OPT_MAX_DISPLACEMENT") == 0)
    {
      f >> opt_max_displacement;
    }
    else if (strcasecmp(key,"OPT_RMS_DISPLACEMENT") == 0)
    {
      f >> opt_rms_displacement;
    }
    else if (strcasecmp(key,"OPT_METHOD") == 0)
    {
      f >> word;
      if (strcasecmp(word,"BFGS")!=0 && strcasecmp(word,"LBFGS")!=0 && strcasecmp(word,"RFO")!=0 && strcasecmp(word,"PRFO")!=0)
      { cerr << "INPUT ERROR: OPT_METHOD must be BFGS, LBFGS, RFO or PRFO." << endl; input_valid=false; break; }
      strncpy(opt_method,word,MAXSTR-1); opt_method[MAXSTR-1]='\0';
    }
    else if (strcasecmp(key,"OPT_HESSIAN") == 0)
    {
      f >> word; opt_hessian=word; for (char& c:opt_hessian) c=toupper(c);
      if (opt_hessian!="NUMERIC" && opt_hessian!="FISCHER" && opt_hessian!="LINDH" && opt_hessian!="BAKER" && opt_hessian!="UNITY")
      { cerr << "INPUT ERROR: OPT_HESSIAN must be NUMERIC, FISCHER, LINDH, BAKER or UNITY." << endl; input_valid=false; break; }
    }
    else if (strcasecmp(key,"OPT_UPDATE") == 0)
    {
      f >> word; opt_update=word; for (char& c:opt_update) c=toupper(c);
      if (opt_update!="BFGS" && opt_update!="MSP" && opt_update!="SR1")
      { cerr << "INPUT ERROR: OPT_UPDATE must be BFGS, MSP or SR1." << endl; input_valid=false; break; }
    }
    else if (strcasecmp(key,"OPT_FOLLOW") == 0)
    {
      if(!(f>>opt_follow)||opt_follow<1){cerr<<"INPUT ERROR: OPT_FOLLOW must be a positive mode number."<<endl;input_valid=false;break;}
    }
    else if (strcasecmp(key,"SCAN_TS") == 0)
    {
      f >> word; scan_ts=strcasecmp(word,"OFF")!=0;
    }
    else if (strcasecmp(key,"DHS_PRODUCT") == 0)
    {
      f >> word; dhs_product=word;
    }
    else if (strcasecmp(key,"IRC") == 0) { f >> word; irc.requested=strcasecmp(word,"OFF")!=0; }
    else if (strcasecmp(key,"IRC_DIRECTION") == 0)
    {
      f >> word; irc.direction=word; for (char& c:irc.direction) c=toupper(c);
      if (irc.direction!="BOTH" && irc.direction!="FORWARD" && irc.direction!="BACKWARD")
      { cerr<<"INPUT ERROR: IRC_DIRECTION must be BOTH, FORWARD or BACKWARD."<<endl;input_valid=false;break; }
    }
    else if (strcasecmp(key,"IRC_STEP") == 0)
    { if(!(f>>irc.step)||!(irc.step>0)||irc.step>1){cerr<<"INPUT ERROR: IRC_STEP must be in (0,1] (bohr amu^1/2)."<<endl;input_valid=false;break;} }
    else if (strcasecmp(key,"IRC_MAX") == 0)
    { if(!(f>>irc.max_steps)||irc.max_steps<1){cerr<<"INPUT ERROR: IRC_MAX must be a positive integer."<<endl;input_valid=false;break;} }
    else if (strcasecmp(key,"IRC_TOL") == 0)
    { if(!(f>>irc.tolerance)||!(irc.tolerance>0)){cerr<<"INPUT ERROR: IRC_TOL must be positive."<<endl;input_valid=false;break;} }
    else if (strcasecmp(key,"IRC_MASS") == 0) { f >> word; irc.mass_weighted=strcasecmp(word,"OFF")!=0; }
    else if (strcasecmp(key,"MD") == 0) { f >> word; md.requested=strcasecmp(word,"OFF")!=0; }
    else if (strcasecmp(key,"MD_STEPS") == 0)
    { if(!(f>>md.steps)||md.steps<1){cerr<<"INPUT ERROR: MD_STEPS must be a positive integer."<<endl;input_valid=false;break;} }
    else if (strcasecmp(key,"MD_TIMESTEP") == 0)
    { if(!(f>>md.timestep_fs)||!(md.timestep_fs>0)){cerr<<"INPUT ERROR: MD_TIMESTEP must be positive (fs)."<<endl;input_valid=false;break;} }
    else if (strcasecmp(key,"MD_TEMPERATURE") == 0)
    { if(!(f>>md.temperature)||!(md.temperature>0)){cerr<<"INPUT ERROR: MD_TEMPERATURE must be positive (K)."<<endl;input_valid=false;break;} }
    else if (strcasecmp(key,"MD_SEED") == 0)
    {
      long long seed=-1;
      if(!(f>>seed)||seed<0||seed>4294967295LL){cerr<<"INPUT ERROR: MD_SEED must be a non-negative integer."<<endl;input_valid=false;break;}
      md.seed=(unsigned)seed;
    }
    else if (strcasecmp(key,"MD_THERMOSTAT") == 0)
    {
      f >> word; md.thermostat=word; for (char& c:md.thermostat) c=toupper(c);
      if (md.thermostat!="NONE" && md.thermostat!="NOSE_HOOVER" && md.thermostat!="BERENDSEN" && md.thermostat!="SCALING")
      {cerr<<"INPUT ERROR: MD_THERMOSTAT must be NONE, NOSE_HOOVER, BERENDSEN or SCALING."<<endl;input_valid=false;break;}
    }
    else if (strcasecmp(key,"MD_NHC_LENGTH") == 0)
    { if(!(f>>md.chain)||md.chain<1||md.chain>20){cerr<<"INPUT ERROR: MD_NHC_LENGTH must be in [1,20]."<<endl;input_valid=false;break;} }
    else if (strcasecmp(key,"MD_NHC_FREQUENCY") == 0)
    { if(!(f>>md.frequency)||!(md.frequency>0)){cerr<<"INPUT ERROR: MD_NHC_FREQUENCY must be positive (cm-1)."<<endl;input_valid=false;break;} }
    else if (strcasecmp(key,"MD_DRIFT_WARNING") == 0 || strcasecmp(key,"MD_DRIFT_FAIL") == 0 || strcasecmp(key,"MD_DRIFT_MIN_PS") == 0)
    {
      double& v=strcasecmp(key,"MD_DRIFT_WARNING")==0?md.drift_warning:strcasecmp(key,"MD_DRIFT_FAIL")==0?md.drift_fail:md.drift_min_ps;
      if(!(f>>v)||!(v>0)){cerr<<"INPUT ERROR: "<<key<<" must be positive."<<endl;input_valid=false;break;}
    }
    else if (strcasecmp(key,"MD_DRIFT_MIN_STEPS") == 0)
    { if(!(f>>md.drift_min_steps)||md.drift_min_steps<1){cerr<<"INPUT ERROR: MD_DRIFT_MIN_STEPS must be a positive integer."<<endl;input_valid=false;break;} }
    else if (strcasecmp(key,"MD_VELOCITIES") == 0) { f >> word; md.velocities=word; }
    else if (strcasecmp(key,"MD_TAU") == 0)
    { if(!(f>>md.tau_fs)||!(md.tau_fs>0)){cerr<<"INPUT ERROR: MD_TAU must be positive (fs)."<<endl;input_valid=false;break;} }
    else if (strcasecmp(key,"MD_SCALE_INTERVAL") == 0)
    { if(!(f>>md.scale_interval)||md.scale_interval<1){cerr<<"INPUT ERROR: MD_SCALE_INTERVAL must be a positive integer."<<endl;input_valid=false;break;} }
    else if (strcasecmp(key,"MD_RESTART") == 0) { f >> word; md.restart=word; }
    else if (strcasecmp(key,"MD_WARM_START") == 0) { f >> word; md.warm_start=strcasecmp(word,"OFF")!=0; }
    else if (strcasecmp(key,"MD_EQUILIBRATION") == 0)
    { if(!(f>>md.equilibration)||md.equilibration<0){cerr<<"INPUT ERROR: MD_EQUILIBRATION is the first step counted (>= 0)."<<endl;input_valid=false;break;} }
    else if (strcasecmp(key,"MD_RDF") == 0) { f >> word; md.rdf=word; }
    else if (strcasecmp(key,"MD_RDF_MAX") == 0)
    { if(!(f>>md.rdf_max)||!(md.rdf_max>0)){cerr<<"INPUT ERROR: MD_RDF_MAX must be positive (angstrom)."<<endl;input_valid=false;break;} }
    else if (strcasecmp(key,"MD_RDF_WIDTH") == 0)
    { if(!(f>>md.rdf_width)||!(md.rdf_width>0)){cerr<<"INPUT ERROR: MD_RDF_WIDTH must be positive (angstrom)."<<endl;input_valid=false;break;} }
    else if (strcasecmp(key,"DISPERSION") == 0)
    {
      f >> word; md.dispersion=word; for (char& c:md.dispersion) c=toupper(c);
      if (md.dispersion!="NONE" && md.dispersion!="D2" && md.dispersion!="D3BJ"){cerr<<"INPUT ERROR: DISPERSION must be NONE, D2 or D3BJ."<<endl;input_valid=false;break;}
    }
    else if (strcasecmp(key,"DISPERSION_S6") == 0 || strcasecmp(key,"DISPERSION_S8") == 0 || strcasecmp(key,"DISPERSION_A1") == 0 || strcasecmp(key,"DISPERSION_A2") == 0)
    {
      double& v=strcasecmp(key,"DISPERSION_S6")==0?md.s6:strcasecmp(key,"DISPERSION_S8")==0?md.s8:strcasecmp(key,"DISPERSION_A1")==0?md.a1:md.a2;
      if(!(f>>v)||!(v>=0)){cerr<<"INPUT ERROR: "<<key<<" must be a non-negative number."<<endl;input_valid=false;break;}
    }
    else if (strcasecmp(key,"OPT_LINESEARCH") == 0)
    {
      f >> word;
      if (strcasecmp(word,"ARMIJO")!=0)
      { cerr << "INPUT ERROR: only OPT_LINESEARCH ARMIJO is available." << endl; input_valid=false; break; }
      strncpy(opt_linesearch,word,MAXSTR-1); opt_linesearch[MAXSTR-1]='\0';
    }
    else if (strcasecmp(key,"OPT_ARMIJO") == 0)
    {
      if(!(f>>opt_armijo)||!(opt_armijo>0)||!(opt_armijo<1)){cerr<<"INPUT ERROR: OPT_ARMIJO must be in (0,1)."<<endl;input_valid=false;break;}
    }
    else if (strcasecmp(key,"OPT_TRUST_MAX") == 0)
    {
      if(!(f>>opt_trust_max)||!(opt_trust_max>0)||opt_trust_max>5){cerr<<"INPUT ERROR: OPT_TRUST_MAX must be in (0,5] bohr."<<endl;input_valid=false;break;}
    }
    else if (strcasecmp(key,"OPT_TRUST_RMS") == 0)
    {
      if(!(f>>opt_trust_rms)||!(opt_trust_rms>0)||opt_trust_rms>5){cerr<<"INPUT ERROR: OPT_TRUST_RMS must be in (0,5] bohr."<<endl;input_valid=false;break;}
    }
    else if (strcasecmp(key,"CONSTRAINT_TOLERANCE") == 0)
    {
      if(!(f>>scan_tolerance)||!(scan_tolerance>0)||scan_tolerance>1e-2){cerr<<"INPUT ERROR: CONSTRAINT_TOLERANCE must be in (0,1e-2]."<<endl;input_valid=false;break;}
    }
    else if (strcasecmp(key,"RESTART_CHECKPOINT") == 0 ||
             strcasecmp(key,"RESTART") == 0)
    {
      f >> word;
      ResolveInputPath(word,restart_checkpoint);
      restart_checkpoint_requested=true;
    }
    else if ((strcasecmp(key,"OUTPUT_DIRECTORY") == 0) ||
             (strcasecmp(key,"RESULT_DIRECTORY") == 0))
    {
      f >> word;
      ResolveInputPath(word,path);
      strncpy(output_directory,path,MAXSTR-1); output_directory[MAXSTR-1]='\0';
    }
    else if (strcasecmp(key,"OUTPUT") == 0)
    {
      f >> word;
      strncpy(result_base,word,MAXSTR-1);
      result_base[MAXSTR-1]='\0';
      // OUTPUT is a base name. Accept an accidental .out suffix without
      // generating names such as Agave.out.out and Agave.out_cycles.csv.
      size_t outlen=strlen(result_base);
      if (outlen>4 && strcasecmp(result_base+outlen-4,".out")==0)
        result_base[outlen-4]='\0';
      snprintf(output_file,MAXSTR,"%s.out",result_base);
    }
    else if (strcasecmp(key,"PROPAGATOR")==0 || strcasecmp(key,"PROPAGATOR_ROUTE")==0)
    {
      string error;
      if (!ReadPropagatorBlock(UpperAscii(key),f,propagator,error))
      { cerr << "INPUT ERROR: " << error << endl; input_valid=false; break; }
    }
    else
    {
      cerr << "INPUT ERROR: unknown keyword [" << key << "]." << endl;
      input_valid=false;
      break;
    }

    // A value that did not parse, or text left over after the expected values
    // (e.g. "MIXING 0.5x"), invalidates the input as it did when the leftover
    // text was read back as a keyword.
    string leftover;
    if (f.fail() || (f >> leftover))
    {
      cerr << "INPUT ERROR: invalid or unexpected value for " << key
           << (leftover.empty() ? string() : " near [" + leftover + "]") << "." << endl;
      input_valid=false;
      break;
    }
  }
  if (input_valid) error_line=0;   // what fails below is not tied to one statement
  if (input_valid && !lexed)
  {
    cerr << "INPUT ERROR: " << lex_error << endl;
    input_valid=false;
  }

  if (input_valid && !qm->mppt->ThresholdsOrdered())   // al final: el orden de las lineas no importa
  {
    cerr << "INPUT ERROR: MP2_DENOMINATOR_ZERO must be below MP2_DENOMINATOR_WARNING, and "
         << "MP2_AMPLITUDE_WARNING below MP2_AMPLITUDE_NONPERTURBATIVE." << endl;
    input_valid=false;
  }

  if (input_valid && qm->mppt->Enabled() &&
      strcasecmp(qm->scf->ReferenceModeName(),"AUTO")==0)
  {
    cerr << "INPUT ERROR: MP2 ON requires an explicit REFERENCE R or REFERENCE U." << endl;
    input_valid=false;
  }

  if (input_valid && propagator.Flag("ENABLE"))
  {
    string error;
    if (!BuildPropagatorPlan(propagator,propagator_plan,error))
    { cerr << "INPUT ERROR: " << error << endl; input_valid=false; }
    else WritePropagatorPlan(cout,propagator,propagator_plan);
  }

  if (!input_valid) return;

  // Batch results are stored beside the input by default, or in
  // OUTPUT_DIRECTORY when explicitly requested.  This removes dependence on
  // the shell working directory.
  if (result_base[0]!='/')
  {
    const char *leaf=strrchr(result_base,'/');
    if (!leaf)
    {
      char fullbase[MAXSTR];
      snprintf(fullbase,MAXSTR,"%s/%s",output_directory,result_base);
      strncpy(result_base,fullbase,MAXSTR-1); result_base[MAXSTR-1]='\0';
    }
  }
  snprintf(output_file,MAXSTR,"%s.out",result_base);
}


// R0.5: parsed state without running the SCF (oracle for the registry/serializer gates).
// Plain "key = value" lines in a fixed order; reals with 17 significant digits.
void JobManager::DumpState(ostream& out) const
{
  const ios::fmtflags flags=out.flags(); const streamsize prec=out.precision(17);
  out << defaultfloat;
  auto B=[](bool v){ return v?"ON":"OFF"; };
  out << "input_valid = " << B(input_valid) << "\n";
  if (!qm || !sys) { out.flags(flags); out.precision(prec); return; }
  out << "natom = " << sys->mol->Natom() << "\n";
  for (int i=0;i<(signed)sys->mol->Natom();i++)
    out << "atom." << i << " = " << sys->mol->atom[i]->label << ' ' << sys->mol->atom[i]->x << ' '
        << sys->mol->atom[i]->y << ' ' << sys->mol->atom[i]->z << "\n";
  out << "quantum_hydrogens = " << sys->QuantumHydrogensMode() << "\n"
      << "hydrogen_wavefunction = " << sys->HydrogenWavefunction() << "\n"
      << "proton_basis_placement = " << sys->ProtonBasisPlacement() << "\n"
      << "proton_fixed_template = " << sys->ProtonFixedTemplate() << "\n"
      << "aux_basis = " << sys->AuxiliaryBasisName() << "\n"
      << "aux_metric_threshold = " << sys->auxiliary_metric_threshold << "\n"
      << "g_solver = " << sys->GMatrixSolverName() << "\n"
      << "g_threshold = " << sys->GThreshold() << "\n"
      << "certify_g_solver = " << B(sys->CertifyGSolver()) << "\n";
  for (size_t i=0;i<sys->species.size();i++)
    out << "species." << i << " = " << qm->scf->SpeciesLabel(sys->species[i]->type) << ' '
        << sys->species[i]->basisname << ' ' << sys->species[i]->ParticleText(ALPHA) << ' '
        << sys->species[i]->ParticleText(BETA) << "\n";
  out << "epc_functional = " << qm->epc_functional << "\n"
      << "grid = " << qm->grid_radial << ' ' << qm->grid_angular << ' ' << qm->grid_block_size << "\n"
      << "grid_radial = " << qm->GridRadialName() << "\n";
  SCF* c=qm->scf;
  out << "scf.method = " << c->method << "\n"
      << "scf.reference = " << c->ReferenceModeName() << "\n"
      << "scf.tolerance = " << c->Tolerance() << "\n"
      << "scf.density_tolerance = " << c->DensityTolerance() << "\n"
      << "scf.streak = " << c->Streak() << "\n"
      << "scf.stagnation = " << c->Stagnation() << "\n"
      << "scf.matrix_tolerances = " << c->orthonormality_tolerance << " " << c->idempotency_tolerance << " " << c->symmetry_tolerance << " " << c->spin_contamination_tolerance << "\n"
      << "scf.residual_tolerance = " << c->ResidualTolerance() << "\n"
      << "scf.fit_tolerance = " << c->FitTolerance() << "\n"
      << "scf.minmax_tolerance = " << c->MinMaxTolerance() << "\n"
      << "scf.diis = " << B(c->DIISEnabled()) << ' ' << c->DIISStart() << ' ' << c->DIISSize() << "\n"
      << "scf.fock_damping = " << B(c->FockDampingEnabled()) << "\n"
      << "scf.mixing = " << c->Mixing() << "\n"
      << "scf.level_shift = " << c->level_shift << "\n"
      << "scf.smear = " << c->smear_width << "\n"
      << "scf.rescue = " << B(c->rescue) << "\n"
      << "scf.stability = " << c->stability << ' ' << c->stability_every << "\n"
      << "scf.proton_roks = " << B(c->proton_roks) << "\n"
      << "scf.screening = " << B(c->ScreeningEnabled()) << ' ' << c->ScreeningTolerance() << "\n"
      << "scf.parallel_integrals = " << B(c->ParallelIntegrals()) << "\n"
      << "scf.proton_exact_exchange = " << B(c->ProtonExactExchange()) << "\n"
      << "scf.proton_exchange_model = " << c->ProtonExchangeModel() << "\n"
      << "scf.proton_correlation_model = " << c->ProtonCorrelationModel() << "\n"
      << "scf.max_cycles = " << c->MaxCycles() << "\n"
      << "mermin = " << B(c->MerminEnabled()) << ' ' << c->MerminEnsembleName() << ' '
      << c->MerminSpinConstraintName() << ' ' << c->MerminTemperature() << ' '
      << c->MerminChemicalPotential(ALPHA) << ' ' << c->MerminChemicalPotential(BETA) << ' '
      << c->MerminMuTolerance() << ' ' << c->MerminParticleTolerance() << "\n";
  const MP2Configuration& m=qm->mppt->configuration;
  out << "mp2 = " << B(m.enabled) << ' ' << B(m.frozen_core) << ' ' << B(m.run_as_diagnostic) << ' '
      << B(m.electronic_contact) << ' ' << B(m.protonic_contact) << "\n"
      << "mp2.thresholds = " << m.denominator_zero << ' ' << m.denominator_warning << ' '
      << m.amplitude_warning << ' ' << m.amplitude_nonperturbative << ' ' << m.amplitude_export_threshold << ' '
      << m.sector_sum_tolerance << ' ' << m.counting_tolerance << ' ' << m.spin_tolerance << ' '
      << m.contact_tolerance << ' ' << m.memory_limit_mb << ' ' << m.maximum_export_rows << "\n";
  for (size_t i=0;i<qm->scan->axes.size();i++)
  {
    const ScanAxis& a=qm->scan->axes[i];
    out << "scan." << i << " = " << a.Name();
    for (size_t k=0;k<a.atoms.size();k++) out << ' ' << a.atoms[k];
    out << ' ' << a.first << ' ' << a.last << ' ' << a.points << "\n";
  }
  if (raman) out << "raman = " << (raman==1?"ADPT":"FF") << "\n";
  out << "gradient = " << B(gradient_requested) << "\n"
      << "freq = " << B(freq_requested) << ' ' << freq_step << ' ' << [&]{string s;for(int a:freq_fix)s+=(s.empty()?"":",")+to_string(a+1);return s.empty()?string("NONE"):s;}() << ' ' << freq_max_force << ' ' << freq_retry << "\n"
      << "nmr = " << B(nmr_requested) << "\n"
      << "thermo = " << B(thermo_requested) << ' ' << thermo_t << ' ' << thermo_p << ' ' << thermo_sigma << ' ' << thermo_tmin << ' ' << thermo_tmax << ' ' << thermo_tstep << ' ' << thermo_omega0 << "\n"
      << "static = " << B(static_requested) << ' ' << static_origin << "\n"
      << "angular_clusters = " << B(cluster_options.enabled) << " " << cluster_options.mesh << " " << cluster_options.tolerance << " " << angular_grid_tol << "\n"
      << "angular_cluster_fractions =" << [&]{string s;for(double x:cluster_options.fractions)s+=" "+to_string(x);return s;}() << "\n"
      << "delta_scf = " << B(delta_scf) << " " << (delta_add?"ADD":"REMOVE") << " " << delta_spin << "\n"
      << "save_all = " << B(save_all) << " " << B(save_all_zip) << "\n"
      << "tddft = " << B(tddft_requested) << " " << tddft_options.tda << " " << tddft_options.triplet << " "
      << tddft_options.nstates << " " << tddft_options.max_iter << " " << tddft_options.tolerance << " "
      << tddft_options.ortho_tol << " " << tddft_options.alpha_tol << "\n"
      << "adpt = " << B(adpt_requested) << " " << adpt_type << " " << adpt_spin << " " << adpt_orbitals << " " << B(adpt_polar) << " " << sys->adpt_kernel_rho_min << "\n"
      << "diagonal_g1pp = " << B(diagonal_g1pp) << " " << diagonal_method << " " << diagonal_spin << " " << diagonal_orbital << "\n"
      << "angular_lmax = " << angular_lmax << "\n"
      << "angular_degeneracy_tol = " << angular_degeneracy_tol << "\n"
      << "opt = " << B(opt_requested) << ' ' << opt_max_cycles << ' ' << opt_step << ' ' << opt_max_force << ' '
      << opt_rms_force << ' ' << opt_max_displacement << ' ' << opt_rms_displacement << ' ' << opt_method << ' '
      << opt_linesearch << "\n"
      << "opt_limits = " << opt_armijo << ' ' << opt_trust_max << ' ' << opt_trust_rms << ' ' << scan_tolerance << "\n"
      << "opt_rfo = " << (opt_hessian.empty()?"-":opt_hessian) << ' ' << (opt_update.empty()?"-":opt_update) << ' ' << opt_follow << ' '
      << B(scan_ts) << ' ' << (dhs_product.empty()?"-":dhs_product) << "\n"
      << "md = " << B(md.requested) << ' ' << md.steps << ' ' << md.timestep_fs << ' ' << md.temperature << ' ' << md.seed << ' ' << md.thermostat << ' '
      << md.chain << ' ' << md.frequency << ' ' << md.equilibration << ' ' << (md.velocities.empty()?"-":md.velocities) << ' ' << (md.rdf.empty()?"-":md.rdf) << ' '
      << md.rdf_max << ' ' << md.rdf_width << ' ' << md.tau_fs << ' ' << md.scale_interval << ' '
      << B(md.warm_start) << ' ' << (md.restart.empty()?"-":md.restart) << "\n"
      // solo si difiere: las referencias de dump-state no cambian
      << (md.drift_warning!=1.0||md.drift_fail!=10.0||md.drift_min_ps!=0.1||md.drift_min_steps!=200 ?
          "md_drift = "+to_string(md.drift_warning)+' '+to_string(md.drift_fail)+' '+to_string(md.drift_min_steps)+' '+to_string(md.drift_min_ps)+"\n" : string())
      << "irc = " << B(irc.requested) << ' ' << irc.direction << ' ' << irc.step << ' ' << irc.max_steps << ' ' << irc.tolerance << ' ' << B(irc.mass_weighted) << "\n"
      << "dispersion = " << md.dispersion << ' ' << md.s6 << ' ' << md.s8 << ' ' << md.a1 << ' ' << md.a2 << "\n"
      << "restart = " << B(restart_checkpoint_requested) << ' ' << (restart_checkpoint_requested?restart_checkpoint:"-") << "\n"
      << "rt = " << B(rt_requested) << ' ' << rt_steps << ' ' << rt_inner_max << ' ' << rt_timestep_as << ' '
      << rt_fock_tolerance << ' ' << rt_energy_tolerance << ' ' << rt_field_type << ' ' << rt_field_amplitude[0]
      << ' ' << rt_field_amplitude[1] << ' ' << rt_field_amplitude[2] << ' ' << rt_gaussian_center_as << ' '
      << rt_gaussian_sigma_as << ' ' << rt_gaussian_omega_au << "\n"
      << "output = " << output_directory << ' ' << result_base << ' ' << output_file << "\n"
      << "propagator_begin\n";
  WritePropagatorInput(out,propagator);
  out << "propagator_end\n";
  out.flags(flags); out.precision(prec);
}

void JobManager::Run()
{
  if (!input_valid || !qm || !qm->setup || sys->mol->Natom()<=0)
  {
    cout << "Cannot run SCF: setup or geometry is incomplete" << endl;
    return;
  }

  qm->results.optimizing=opt_requested;
  qm->results.scanning=!qm->scan->axes.empty();
  qm->results.UpdateModel(qm);
  cout << "AGAVE RESULT DIRECTORY: " << output_directory << endl;
  cout << "AGAVE RESULT BASE: " << result_base << endl;
  cout << "AGAVE MAIN REPORT: " << output_file << endl;
  ofstream f(output_file);
  if (!f.good())
  {
    cout << "Cannot open output file " << output_file << endl;
    return;
  }
  f << "AGAVE MULTICOMPONENT SCF REPORT\n";
  f << "Version: " << AGAVE_VERSION_NAME << "\n";
  f << "Result schema: " << AGAVE_RESULT_SCHEMA << "\n";
  sys->WriteProtonSettings(f);
  f << "================================\n\n";
  f << "CALCULATION SETTINGS\n";
  f << "+-----------------------------+-----------------------------+\n";
  f << "| Item                        | Value                       |\n";
  f << "+-----------------------------+-----------------------------+\n";
  f << left
    << "| " << setw(28) << "Method" << "| " << setw(28) << qm->scf->method << "|\n"
    << "| " << setw(28) << "Energy tolerance" << "| " << setw(28) << scientific << qm->scf->Tolerance() << "|\n"
    << "| " << setw(28) << "Global residual tolerance" << "| " << setw(28) << qm->scf->ResidualTolerance() << "|\n"
    << "| " << setw(28) << "Fit tolerance" << "| " << setw(28) << qm->scf->FitTolerance() << "|\n"
    << "| " << setw(28) << "MinMax M tolerance" << "| " << setw(28) << qm->scf->MinMaxTolerance() << "|\n"
    << "| " << setw(28) << "Density-change guard" << "| " << setw(28) << qm->scf->DensityTolerance() << "|\n"
    << "| " << setw(28) << "DIIS" << "| " << setw(28) << (qm->scf->DIISEnabled()?"ON":"OFF") << "|\n"
    << "| " << setw(28) << "Fock damping" << "| " << setw(28) << (qm->scf->FockDampingEnabled()?"ON":"OFF") << "|\n"
    << "| " << setw(28) << "Mixing parameter" << "| " << setw(28) << qm->scf->Mixing() << "|\n"
    << "| " << setw(28) << "Integral screening" << "| " << setw(28) << (qm->scf->ScreeningEnabled()?"ON":"OFF") << "|\n"
    << "| " << setw(28) << "Screening threshold" << "| " << setw(28) << qm->scf->ScreeningTolerance() << "|\n"
    << "| " << setw(28) << "Parallel integrals" << "| " << setw(28) << (qm->scf->ParallelIntegrals()?"ON":"OFF") << "|\n"
    << "| " << setw(28) << "Proton exchange model" << "| " << setw(28) << qm->scf->ProtonExchangeModel() << "|\n"
    << "| " << setw(28) << "Proton correlation" << "| " << setw(28) << qm->scf->ProtonCorrelationModel() << "|\n"
    << "| " << setw(28) << "ADFT grid" << "| " << setw(28) << (qm->adft?to_string(qm->grid_radial)+"x"+to_string(qm->grid_angular):string("NONE")) << "|\n"
    << "| " << setw(28) << "ADFT radial grid" << "| " << setw(28) << (qm->adft?qm->GridRadialName():"NONE") << "|\n"
    << "| " << setw(28) << "Auxiliary basis" << "| " << setw(28) << sys->AuxiliaryBasisName() << "|\n"
    << "| " << setw(28) << "Aux metric relative cutoff" << "| " << setw(28) << scientific << sys->auxiliary_metric_threshold << "|\n"
    << "| " << setw(28) << "EPC functional" << "| " << setw(28) << qm->epc_functional << "|\n"
    << "| " << setw(28) << "Maximum cycles" << "| " << setw(28) << fixed << qm->scf->MaxCycles() << "|\n"
    << "| " << setw(28) << "Mermin M0-M2" << "| " << setw(28) << (qm->scf->MerminEnabled()?"ON":"OFF") << "|\n"
    << "| " << setw(28) << "Mermin ensemble" << "| " << setw(28) << qm->scf->MerminEnsembleName() << "|\n"
    << "| " << setw(28) << "Spin constraint" << "| " << setw(28) << qm->scf->MerminSpinConstraintName() << "|\n"
    << "| " << setw(28) << "Temperature (K)" << "| " << setw(28) << qm->scf->MerminTemperature() << "|\n"
    << "| " << setw(28) << "mu alpha / beta" << "| " << setw(13) << qm->scf->MerminChemicalPotential(ALPHA)
    << " / " << setw(12) << qm->scf->MerminChemicalPotential(BETA) << "|\n"
    << "| " << setw(28) << "mu solver tolerance" << "| " << setw(28) << qm->scf->MerminMuTolerance() << "|\n"
    << "| " << setw(28) << "CANON_FD particle tol" << "| " << setw(28) << qm->scf->MerminParticleTolerance() << "|\n"
    << "| " << setw(28) << "RT-ADFT" << "| " << setw(28) << (rt_requested?"ON":"OFF") << "|\n"
    << "| " << setw(28) << "RT steps" << "| " << setw(28) << rt_steps << "|\n"
    << "| " << setw(28) << "RT dt (as)" << "| " << setw(28) << rt_timestep_as << "|\n"
    << "| " << setw(28) << "RT field" << "| " << setw(28) << rt_field_type << "|\n";
  f << "| " << setw(28) << "HF reference request" << "| " << setw(28) << qm->scf->ReferenceModeName() << "|\n"
    << "| " << setw(28) << "MP2 post-SCF" << "| " << setw(28) << (qm->mppt->Enabled()?"ON":"OFF") << "|\n"
    << "| " << setw(28) << "MP2 core policy" << "| " << setw(28)
    << (qm->mppt->configuration.frozen_core?"FROZEN_CORE":"ALL_ELECTRONS") << "|\n";
  f << "+-----------------------------+-----------------------------+\n\n";

  f << "CLASSICAL GEOMETRY (ANGSTROM)\n";
  f << "+------+----------+----------------+----------------+----------------+\n";
  f << "| Atom | Element  | x              | y              | z              |\n";
  f << "+------+----------+----------------+----------------+----------------+\n";
  for (int i=0;i<(signed)sys->mol->Natom();i++)
    f << "| " << right << setw(4) << i+1 << " | " << left << setw(8) << sys->mol->atom[i]->label
      << " | " << right << fixed << setw(14) << setprecision(8) << BohrToAngstrom(sys->mol->atom[i]->x)
      << " | " << setw(14) << BohrToAngstrom(sys->mol->atom[i]->y)
      << " | " << setw(14) << BohrToAngstrom(sys->mol->atom[i]->z) << " |\n";
  f << "+------+----------+----------------+----------------+----------------+\n";
  f << "Classical atoms: " << sys->mol->Natom()
    << "    Active quantum species: " << sys->species.size() << "\n\n";

  f << "QUANTUM SPECIES AND PREFLIGHT SIZE\n";
  f << "+-------+------------+----------------------+--------+--------+-----------+--------+\n";
  f << "| Index | Type       | Basis                | Alpha  | Beta   | Functions | Shells |\n";
  f << "+-------+------------+----------------------+--------+--------+-----------+--------+\n";
  vector<long long> shell_pairs(sys->species.size(),0);
  for (size_t is=0;is<sys->species.size();is++)
  {
    Species *sp=sys->species[is];
    long long nsh=0;
    if (sp && sp->basis)
      for (size_t ia=0;ia<sp->basis->set.size();ia++)
        if (sp->basis->set[ia]) nsh+=sp->basis->set[ia]->shell.size();
    shell_pairs[is]=nsh*(nsh+1)/2;
    f << "| " << right << setw(5) << is << " | " << left << setw(10) << qm->scf->SpeciesLabel(sp->type)
      << " | " << setw(20) << sp->basisname << " | " << right << setw(6) << sp->ParticleText(ALPHA)
      << " | " << setw(6) << sp->ParticleText(BETA)
      << " | " << setw(9) << (sp->basis?sp->basis->nco:0)
      << " | " << setw(6) << nsh << " |\n";
  }
  f << "+-------+------------+----------------------+--------+--------+-----------+--------+\n";
  long long rough_quartets=0;
  for (size_t i=0;i<shell_pairs.size();i++)
    for (size_t j=i;j<shell_pairs.size();j++)
      rough_quartets+=shell_pairs[i]*shell_pairs[j];
  f << "Rough unscreened shell-pair product count per Fock build: " << rough_quartets << "\n";
  f << "This is a preflight upper-size indicator, not the number of ERIs actually evaluated after symmetry/screening.\n\n";

  qm->scf->SeekConvergence();
  if (qm->scf->stability) qm->scf->CheckStability();
  const vector<double>& energies=qm->scf->EnergyHistory();
  const vector<double>& errors=qm->scf->ErrorHistory();
  const vector<double>& densities=qm->scf->DensityHistory();
  const vector<double>& residuals=qm->scf->ResidualHistory();
  const vector<double>& block_residuals=qm->scf->MaximumResidualHistory();
  const vector<double>& fits=qm->scf->FitHistory();
  const vector<double>& minmax=qm->scf->MinMaxHistory();

  f << "SCF ITERATIONS\n";
  f << "+-------+----------------------+-------------+-------------+-------------+-------------+-------------+-------------+\n";
  f << "| Cycle | Energy / Eh          | |dE| / Eh   | Rglobal RMS | Rblock max  | dP guard    | Fit RMS     | M gap       |\n";
  f << "+-------+----------------------+-------------+-------------+-------------+-------------+-------------+-------------+\n";
  for (size_t i=0;i<energies.size();i++)
    f << "| " << right << setw(5) << i+1 << " | " << fixed << setw(20) << setprecision(12) << energies[i]
      << " | " << scientific << setw(11) << setprecision(3) << fabs(errors[i])
      << " | " << setw(11) << (i<residuals.size()?residuals[i]:0.0)
      << " | " << setw(11) << (i<block_residuals.size()?block_residuals[i]:0.0)
      << " | " << setw(11) << (i<densities.size()?densities[i]:0.0)
      << " | " << setw(11) << (i<fits.size()?fits[i]:0.0)
      << " | " << setw(11) << (i<minmax.size()?minmax[i]:0.0) << " |\n";
  f << "+-------+----------------------+-------------+-------------+-------------+-------------+-------------+-------------+\n\n";

  f << "FINAL CERTIFICATION\n";
  f << "+------------+------+-------------+-------------+-------------+-------------+--------+\n";
  f << "| Species    | Spin | Tr(P S)-N   | PSP-P       | FPS-SPF     | C^TSC-I     | Status |\n";
  f << "+------------+------+-------------+-------------+-------------+-------------+--------+\n";
  for (size_t is=0;is<sys->species.size();is++)
  {
    Species *sp=sys->species[is];
    for (int spin=0;spin<sp->nspin;spin++)
    {
      const bool thermal_electronic=qm->scf->MerminEnabled() && sp->type==ELECTRON;
      const bool macro=(thermal_electronic && strcasecmp(qm->scf->MerminEnsembleName(),"MACROCANON")==0);
      const bool free_spin=(thermal_electronic && strcasecmp(qm->scf->MerminSpinConstraintName(),"FREE")==0);
      const bool per_spin_constraint=!thermal_electronic || (!macro && !free_spin);
      const double dn=per_spin_constraint ? fabs(sp->ParticleNumber(spin)-sp->ParticleTarget(spin)) : 0.0;
      const double idem=sp->IdempotencyError(spin);   // -1: no evaluada
      const double comm=sp->CommutatorError(spin);
      const double orth=sp->OrthonormalityError(spin);
      const bool pass=sp->MatricesFinite() && (!per_spin_constraint || dn<=qm->scf->MerminParticleTolerance()) &&
                      (thermal_electronic || idem<=1.0e-5) &&
                      comm<=qm->scf->ResidualTolerance() && orth<=1.0e-7;
      f << "| " << left << setw(10) << qm->scf->SpeciesLabel(sp->type)
        << " | " << right << setw(4) << spin
        << " | " << scientific << setw(11) << setprecision(3) << dn
        << " | " << setw(11);
      if (idem<0.0) f << "n/e"; else f << idem;
      f << " | " << setw(11) << comm
        << " | " << setw(11) << orth << " | " << left << setw(6) << (pass?"PASS":"FAIL") << " |\n";
    }
  }
  f << "+------------+------+-------------+-------------+-------------+-------------+--------+\n\n";

  f << "RESULT\n";
  f << "Status             : " << (qm->scf->Converged()?"CONVERGED AND CERTIFIED":"FAILED OR NOT CERTIFIED") << "\n";
  if (qm->scf->stability)
    f << "Orbital stability  : " << (qm->scf->stability_status.empty()?"NOT EVALUATED":qm->scf->stability_status) << "\n";
  if (qm->scf->Failed()) f << "Reason             : " << qm->scf->FailureReason() << "\n";
  if (*qm->scf->RetryName()) f << "SCF retry          : " << qm->scf->RetryName() << "\n";
  f << qm->scf->AufbauWarning() << qm->scf->HalfFilledWarning();
  qm->scf->PrintSmearing(f);
  const string warning=RunArchive::ModelWarning(qm);
  if (!warning.empty())
  {
    f << "WARNING            : " << warning << "\n";
    cout << "WARNING: " << warning << endl;
  }
  f << fixed << setprecision(16) << "Final energy       : " << qm->scf->PhysicalEnergy() << " Eh\n";
  f << scientific << "Final |dE| diagnostic: " << fabs(qm->scf->Error()) << " Eh\n";
  f << "Final |dPhi|        : " << fabs(qm->scf->ThermodynamicError()) << " Eh\n";
  if (qm->scf->MerminEnabled())
  {
    f << "Final entropy S     : " << qm->scf->MerminEntropy() << " Eh/K\n";
    f << "Final Helmholtz A   : " << qm->scf->MerminFreeEnergy() << " Eh\n";
    f << "Final grand Omega   : " << qm->scf->MerminGrandPotential() << " Eh\n";
    f << "Final magnetization : " << qm->scf->MerminMagnetization() << "\n";
  }
  f << "Final Rglobal RMS  : " << qm->scf->ResidualError() << "\n";
  if (qm->scf->Converged())
    f << "Visualization file : " << result_base << ".agvchk (certified)\n";
  else
    f << "Visualization file : " << result_base << ".agvchk (NON-CERTIFIED final cycle)\n";
  f.close();

  if (!qm->scf->SaveResults(result_base))
    cout << "WARNING: one or more result files could not be saved" << endl;

  if (qm->mppt->Enabled())
  {
    const bool mp2ok=qm->mppt->Run(result_base);
    cout << "MP2 POSTPROCESS: " << (mp2ok?"COMPLETED":"PARTIAL/FAILED")
         << " certification=" << (qm->mppt->LastRunCertified()?"CERTIFIED":"NOT_CERTIFIED")
         << " status=" << qm->mppt->LastStatus() << endl;
    qm->scf->SaveResults(result_base);
  }

  if (tddft_requested)
  {
    if (opt_requested || md.requested || irc.requested)
      cout << "TDDFT: NOT STARTED: fixed nuclei only; remove OPT, MD and IRC." << endl;
    else
    {
      const bool done=qm->tddft->Run(tddft_options,result_base);
      cout << "TDDFT POSTPROCESS: " << (done?"COMPLETED":"FAILED") << endl;
      qm->scf->SaveResults(result_base);   // el .agvchk guarda los estados excitados
    }
  }

  if (adpt_requested)
  {
    // tambien si el scf no certifica: que no queden resultados de otra corrida
    for (const char* f:{"_adpt.csv","_adpt_fukui.csv","_adpt_alpha.csv"}) remove((string(result_base)+f).c_str());
    if (getenv("AGAVE_STATIC_FIELD") && qm->scf->Converged())
      for (size_t is=0;is<sys->species.size();is++)
      {
        Species *sp=sys->species[is]; double dd[3];
        if (!sp->D[0]) sp->EvaluateDipoleMatrices();
        sp->Dipole(dd);
        cout << "SPECIES DIPOLE " << is << " (a.u.): " << setprecision(10) << dd[0] << " " << dd[1] << " " << dd[2] << endl;
      }
    if (!qm->scf->Converged()) cout << "ADPT NOT STARTED: stationary reference is not certified." << endl;
    else
    {
      const bool done=RunADPT(result_base);
      cout << "ADPT POSTPROCESS: " << (done?"COMPLETED":"FAILED") << endl;
    }
  }

  if (propagator.Flag("ENABLE"))
  {
    string pstatus;
    const char* stop=getenv("AGAVE_PROPAGATOR_CANCEL_AT");   // test hook: cancel when a stage with this prefix starts
    const PropagatorStage stage=[stop](const string& s)->bool
    { cout << "PROPAGATOR STAGE: " << s << endl; return !(stop && *stop && s.compare(0,strlen(stop),stop)==0); };
    // On false, pstatus always starts with NOT RUN, FAILED or CANCELLED.
    if (!RunPropagator(qm,propagator,propagator_plan,result_base,pstatus,stage) && pstatus.compare(0,7,"NOT RUN")!=0 &&
        pstatus.compare(0,6,"FAILED")!=0 && pstatus!="CANCELLED") pstatus="FAILED: "+pstatus;
    cout << "PROPAGATOR POSTPROCESS: " << pstatus << endl;
    qm->scf->SaveResults(result_base);   // the propagator tables are now in the archive
  }

  if (rt_requested)
  {
    if (!qm->scf->Converged())
      cout << "RT-ADFT NOT STARTED: stationary reference is not certified." << endl;
    else
    {
      qm->PrepareForRT();
      if (qm->rtadft)
      {
        qm->rtadft->SetTimeStepAttoseconds(rt_timestep_as);
        qm->rtadft->SetInnerMaxIterations(rt_inner_max);
        qm->rtadft->SetFockTolerance(rt_fock_tolerance);
        qm->rtadft->SetEnergyTolerance(rt_energy_tolerance);
        if (strcasecmp(rt_field_type,"KICK")==0)
          qm->rtadft->SetFieldKick(rt_field_amplitude[0],rt_field_amplitude[1],rt_field_amplitude[2]);
        else if (strcasecmp(rt_field_type,"GAUSSIAN")==0)
          qm->rtadft->SetFieldGaussian(rt_field_amplitude[0],rt_field_amplitude[1],rt_field_amplitude[2],
                                      rt_gaussian_center_as,rt_gaussian_sigma_as,rt_gaussian_omega_au);
        else qm->rtadft->SetFieldNone();
        if (qm->rtadft->Setup())
        {
          const int nrun=(rt_steps>0 ? rt_steps : 1);
          const bool rtok=qm->rtadft->Run(nrun,result_base);
          cout << "RT-ADFT STATUS: " << (rtok?"COMPLETED":"STOPPED/FAILED") << endl;
        }
      }
    }
  }

  if (gradient_requested && qm->scf->Converged())
  {
    Gradient gradient(qm);
    const bool gok=gradient.EvaluateForOptimization();
    if (!gradient.RejectReason().empty())   // rechazado: ninguna tabla
      cout << "GRADIENT: failed complete=no reason=" << gradient.RejectReason() << endl;
    else
    {
      const string gradient_mode=gradient.IsComplete() ? "ANALYTICAL_COMPLETE"
                                                        : "ANALYTICAL_UNAVAILABLE";
      ResultTable gout(qm,"gradient_vector");
      if (gout.good())
      {
        gout << "atom_index,element,x,y,z,gradient_mode,complete\n";
        for (int a=0;a<sys->mol->Natom();a++)
          gout << a << "," << sys->mol->atom[a]->label << ","
               << setprecision(16) << (*gradient.gradient[a])[0] << ","
               << (*gradient.gradient[a])[1] << "," << (*gradient.gradient[a])[2]
               << "," << gradient_mode
               << "," << (gradient.IsComplete()?1:0) << "\n";
      }
      gradient.WriteStatus((string(result_base)+"_gradient_status.csv").c_str());
      gradient.WriteComponents((string(result_base)+"_gradient_components.csv").c_str());
      gout.close();qm->scf->SaveResults(result_base);
      cout << "GRADIENT: " << (gok?"evaluated":"failed")
           << " mode=" << gradient_mode
           << " complete=" << (gradient.IsComplete()?"yes":"no")
           << " archive=" << result_base << ".agvchk" << endl;
    }
  }

  auto opt_setup=[&]
  {
    qm->opt->Setup();
    qm->opt->SetMaxCycles(opt_max_cycles);
    qm->opt->SetMethod(opt_method);
    qm->opt->SetStep(opt_step);
    qm->opt->armijo=opt_armijo;qm->opt->trust_max=opt_trust_max;qm->opt->trust_rms=opt_trust_rms;
    qm->opt->constraints.tolerance=scan_tolerance;
    qm->opt->SetForceTolerances(opt_max_force,opt_rms_force);
    qm->opt->SetDisplacementTolerances(opt_max_displacement,opt_rms_displacement);
    qm->opt->SetOutputBase(result_base);
    qm->opt->hessian_model=opt_hessian; qm->opt->hessian_update=opt_update; qm->opt->follow_mode=opt_follow;
  };
  auto opt_run=[&]
  {
    while(!qm->opt->Converged() && !qm->opt->Stopped() && qm->opt->Cycle()<qm->opt->MaxCycles())
      qm->opt->Step();
    cout<<"OPT STATUS: "<<(qm->opt->Converged()?"CONVERGED":"STOPPED")
        <<" cycles="<<qm->opt->Cycle()<<" reason="<<qm->opt->LastReason()<<endl;
  };
  if (md.dispersion!="NONE" && !md.requested)
    cout<<"DISPERSION NOT APPLIED: it is only available with MD ON"<<endl;
  if (md.requested)
  {
    string why;
    if (opt_requested || freq_requested || thermo_requested) cout<<"MD NOT STARTED: MD cannot be combined with OPT, FREQUENCY or THERMO"<<endl;
    else if (!qm->scf->Converged()) cout<<"MD NOT STARTED: stationary reference is not certified."<<endl;
    else
    {
      const bool done=RunMD(qm,sys,md,result_base,why);
      cout<<"MD STATUS: "<<(done?"COMPLETED":"STOPPED reason="+why)<<endl;
      qm->scf->SaveResults(result_base);
    }
  }
  if (opt_requested && !md.requested)
  {
    if (!qm->scf->Converged())
    {
      cout << "OPT NOT STARTED: stationary reference is not certified." << endl;
    }
    else
    {
      opt_setup();
      if(!dhs_product.empty()) {
        // DHS entre la geometria de entrada y el producto, luego P-RFO desde el punto medio
        vector<double> a,b; string why;
        ifstream xyz(dhs_product.c_str());
        int n=0; string line;
        if (xyz>>n && n==sys->mol->Natom()) { getline(xyz,line); getline(xyz,line);
          for (int i=0;i<n;i++) { string el; double r[3]; if (!(xyz>>el>>r[0]>>r[1]>>r[2])) break;
            if (strcasecmp(el.c_str(),ELEMENT_SYMBOL[sys->mol->atom[i]->atomic_number])!=0) break;
            for (int k=0;k<3;k++) b.push_back(AngstromToBohr(r[k])); } }
        QMEngine engine(qm); engine.warm_start=true; engine.Coordinates(a);
        if (b.size()!=a.size()) cout<<"DHS: FAILED failure=DHS_PRODUCT must be an xyz with the same atoms in the same order"<<endl;
        else {
          DHS dhs(&engine);
          ofstream table((string(result_base)+"_dhs_steps.csv").c_str());
          table<<setprecision(12);
          if (!dhs.Run(a,b,table)) cout<<"DHS: FAILED failure="<<dhs.failure<<" distance="<<dhs.distance<<endl;
          else {
            cout<<"DHS: COMPLETED distance="<<dhs.distance<<endl;
            EnergyGradient at;
            if (!engine.Evaluate(dhs.guess,false,at)) cout<<"DHS: FAILED failure="<<at.failure<<endl;
            else { opt_setup(); qm->opt->SetMethod("PRFO"); qm->opt->follow_direction=dhs.direction; opt_run(); }
          }
        }
      }
      else if(!qm->scan->axes.empty()) {
        string error;
        if(!qm->scan->Start(error)) cout<<"SCAN NOT STARTED: "<<error<<endl;
        else {
          while(qm->scan->Active()) qm->scan->Step();
          cout<<"SCAN STATUS: "<<qm->scan->Status()<<" point="<<qm->scan->Point()<<"/"<<qm->scan->Total()<<endl;
          if (scan_ts && qm->scan->Completed())
          {
            // punto mas alto del barrido como arranque de P-RFO
            vector<const GeometryFrame*> points;
            for (const GeometryFrame& f:qm->results.trajectory) if (f.reason=="scan_point_point_converged") points.push_back(&f);
            size_t top=0;
            for (size_t i=1;i<points.size();i++) if (points[i]->energy>points[top]->energy) top=i;
            if (qm->scan->axes.size()!=1 || top==0 || top+1>=points.size())
              cout<<"SCAN TS: NOT STARTED: needs a one-coordinate scan with an interior maximum"<<endl;
            else
            {
              const vector<double> guess=points[top]->xyz;
              vector<double> along;
              QMEngine engine(qm); EnergyGradient at;
              if (!qm->scan->axes[0].Jacobian(guess,along) || !engine.Evaluate(guess,false,at)) cout<<"SCAN TS: NOT STARTED: "<<at.failure<<endl;
              else
              {
                cout<<"SCAN TS: guess point="<<top+1<<endl;
                opt_setup(); qm->opt->SetMethod("PRFO"); qm->opt->follow_direction=along; opt_run();
              }
            }
          }
        }
      } else {
        if (restart_checkpoint_requested)
        {
          string file=restart_checkpoint,why;
          const size_t dot=file.rfind(".agvchk");
          if (dot!=string::npos) file.erase(dot);
          const bool kept=qm->opt->ReadHessian(file+"_opt_hessian.txt",why);
          cout<<"OPT RESTART: "<<(kept?"Hessian kept":"new initial Hessian, "+why)<<endl;
        }
        opt_run();
      }
      if(qm->mppt->Enabled()) qm->mppt->Run(result_base);
      qm->scf->SaveResults(result_base);
    }
  }
  if (irc.requested)
  {
    if (md.requested) cout<<"IRC NOT STARTED: IRC cannot be combined with MD"<<endl;
    else if (!qm->scf->Converged()) cout<<"IRC NOT STARTED: stationary reference is not certified."<<endl;
    else if (opt_requested && !qm->opt->Converged()) cout<<"IRC NOT STARTED: the optimization did not converge"<<endl;
    else
    {
      string why;
      irc.hessian_step=freq_step;
      const bool done=RunIRC(qm,sys,irc,result_base,why);
      cout<<"IRC STATUS: "<<(done?"COMPLETED":"STOPPED reason="+why)<<endl;
      qm->scf->SaveResults(result_base);
    }
  }
  if (nmr_requested)
  {
    string why;
    if (!qm->scf->Converged()) cout << "NMR NOT STARTED: the SCF did not converge" << endl;
    else if (!RunNMR(qm,sys,why)) cout << "NMR: FAILED failure=" << why << endl;
  }
  if ((freq_requested || thermo_requested) && !md.requested)
  {
    if (!qm->scf->Converged()) cout << "FREQUENCY NOT STARTED: stationary reference is not certified." << endl;
    else
    {
      QMEngine engine(qm);
      Hessian hessian(&engine);
      hessian.step=freq_step; hessian.fixed=freq_fix; hessian.dipole_derivatives=true;
      if (raman==1 && (!qm->adft || qm->scf->MerminEnabled())) cout << "RAMAN: NOT STARTED: ADPT needs ADFT at integer occupations (use RAMAN ON)" << endl;
      else hessian.polarizability=raman;
      if (hessian.polarizability==1 && sys->adpt_kernel_rho_min<=0.0)
        cout << "WARNING: RAMAN ADPT without ADPT_KERNEL_RHO_MIN: alpha can jump with the geometry and spoil the activities (1e-5 works for H2 and H2O; check a second value, diffuse tails are sensitive to it)" << endl;
      hessian.max_force=freq_max_force>0.0 ? freq_max_force : opt_max_force;
      bool fixok=true;
      for (int a:freq_fix) if (a>=sys->mol->Natom()) fixok=false;
      bool done=false;
      if (fixok) for (int attempt=0;;attempt++)
      {
        done=hessian.Compute();
        if (done || !hessian.not_stationary) break;
        cout << "FREQUENCY: not stationary, max force " << scientific << setprecision(3) << hessian.gmax << " > " << hessian.max_force << defaultfloat << " (attempt " << attempt << " of " << freq_retry << ")" << endl;
        if (attempt>=freq_retry || !qm->scan->axes.empty()) break;
        opt_setup(); opt_run();
        if (!qm->scf->Converged()) break;
      }
      if (!fixok) cout << "HESSIAN: FAILED failure=FREQ_FIX atom out of range" << endl;
      else if (!done) cout << "HESSIAN: FAILED failure=" << hessian.failure << endl;
      else
      {
        if (hessian.residual>0.0)
        {
          ostringstream t;   // sin tocar el formato de cout, que heredan las lineas de termoquimica
          t << "HESSIAN SCF: RESIDUAL_TOLERANCE " << scientific << setprecision(1) << hessian.residual << " used for the dipole/polarizability derivatives (input " << qm->scf->ResidualTolerance() << ")";
          cout << t.str() << endl;
        }
        hessian.Write((string(result_base)+"_hessian.csv").c_str());
        cout << "HESSIAN: COMPLETED step=" << freq_step << " evaluations=" << hessian.evaluations << " file=" << result_base << "_hessian.csv" << endl;
        vector<int> z; for (int a=0;a<sys->mol->Natom();a++) z.push_back(sys->mol->atom[a]->atomic_number);
        Vibrations vib;
        if (!vib.Compute(z,hessian.x0,hessian.h,freq_fix,&hessian.dmu,&hessian.dalpha)) cout << "VIBRATIONS: FAILED failure=" << vib.failure << endl;
        else
        {
          vib.Write((string(result_base)+"_frequencies.csv").c_str(),(string(result_base)+"_modes.csv").c_str());
          vib.WriteSpectrum((string(result_base)+"_ir_spectrum.csv").c_str());
          if (thermo_requested)
          {
            Thermo th; string why; int mult=1; const int ie=sys->FindSpeciesIndex(ELECTRON);
            if (ie>=0) mult=int(lround(sys->species[ie]->npart[ALPHA]-sys->species[ie]->npart[BETA]))+1;
            if (!freq_fix.empty()) cout << "THERMO: NOT STARTED: FREQ_FIX leaves partial modes" << endl;
            else if (!th.Setup(z,hessian.x0,vib.frequency,mult,thermo_sigma,why)) cout << "THERMO: FAILED failure=" << why << endl;
            else
            {
              ThermoPoint p; th.Evaluate(thermo_t,thermo_p,thermo_omega0,p);
              const double kj=1.0/2625.4996394799;
              cout << "THERMO: T=" << setprecision(2) << thermo_t << " K P=" << setprecision(4) << thermo_p << " bar sigma=" << th.sigma
                   << " multiplicity=" << mult << " imaginary_neglected=" << th.nneglected << endl
                   << "THERMO RRHO: ZPE=" << setprecision(3) << p.zpe << " kJ/mol H=" << p.h << " kJ/mol S=" << p.s << " J/(K mol) G=" << p.g
                   << " kJ/mol Cp=" << p.cp << " J/(K mol)" << endl
                   << "THERMO QRRHO: omega0=" << setprecision(1) << thermo_omega0 << " cm-1 S=" << setprecision(3) << p.sq << " J/(K mol) H=" << p.hq << " kJ/mol G=" << p.gq << " kJ/mol" << endl
                   << "THERMO ENERGIES (Eh): E0=" << setprecision(8) << hessian.e0 << " E0+ZPE=" << hessian.e0+p.zpe*kj << " E0+ZPE+H=" << hessian.e0+(p.zpe+p.h)*kj
                   << " E0+ZPE+G=" << hessian.e0+(p.zpe+p.g)*kj << " E0+ZPE+Gq=" << hessian.e0+(p.zpe+p.gq)*kj << endl;
              if (th.WriteScan((string(result_base)+"_thermo.csv").c_str(),thermo_tmin,thermo_tmax,thermo_tstep,thermo_p,thermo_omega0))
                cout << "THERMO: scan file=" << result_base << "_thermo.csv" << endl;
            }
          }
          cout << "VIBRATIONS: COMPLETED projected=" << vib.ntr << " imaginary=" << vib.nimaginary << " zpe_Eh=" << setprecision(10) << vib.zpe << endl;
          cout << "FREQUENCIES (cm-1):";
          for (double w:vib.frequency) cout << ' ' << fixed << setprecision(2) << w;
          cout << endl;
          if (vib.intensity.size()==vib.frequency.size())
          {
            cout << "IR INTENSITIES (km/mol):";
            for (double a:vib.intensity) cout << ' ' << fixed << setprecision(1) << a;
            cout << endl;
          }
          if (vib.raman.size()==vib.frequency.size() && !vib.raman.empty())
          {
            cout << "RAMAN ACTIVITIES (A^4/amu):";
            for (double a:vib.raman) cout << ' ' << fixed << setprecision(3) << a;
            cout << endl << "RAMAN DEPOLARIZATION (polarized):";
            for (double a:vib.depol_p) cout << ' ' << fixed << setprecision(3) << a;
            cout << endl;
          }
        }
      }
    }
  }
  if(static_requested) {
    StaticReport report;
    if(!StaticAnalysis::Run(qm,static_origin,report,angular_grid_tol,0,angular_lmax,angular_degeneracy_tol,0,&cluster_options))cout<<"STATIC ANALYSIS: "<<report.error<<endl;
    else {
      cout<<"STATIC ANALYSIS: "<<report.values.size()<<" observables retained"<<endl;qm->scf->SaveResults(result_base);
      if(!report.cluster_report.empty()){ofstream cf((string(result_base)+"_angular_clusters.csv").c_str());cf<<report.cluster_report;}
      {ofstream rf((string(result_base)+"_angular_radial.csv").c_str());rf<<report.radial_report;}
    }
  }
  if(delta_scf) { // last: it changes the proton count and restores it, so earlier phases saw the initial state
    vector<DeltaSCFRow> rows;string error;
    if(!DeltaSCF::Run(qm,delta_add,delta_spin,result_base,rows,error))cout<<"DELTA_SCF: "<<error<<endl;
    else {cout<<"DELTA_SCF: "<<rows.size()<<" final sectors"<<endl;qm->scf->SaveResults(result_base);}
  }
  if((delta_scf||diagonal_g1pp||propagator.Flag("ENABLE"))&&!DeltaSCF::WriteAffinity(qm,result_base,delta_scf,propagator.Flag("ENABLE"),diagonal_g1pp?diagonal_method.c_str():0,diagonal_spin,diagonal_orbital))cout<<"PROTON AFFINITY: table not written"<<endl;
  if(delta_scf||diagonal_g1pp||propagator.Flag("ENABLE")) qm->scf->SaveResults(result_base);   // also when the standalone CSV failed: the archive holds the table
  {
    const string manifest_name=string(result_base)+"_files.txt";
    ofstream mf(manifest_name.c_str());
    if (mf.good())
    {
      mf << "AGAVE RESULT FILE MANIFEST\n"
         << "Version: " << AGAVE_VERSION_NAME << "\n"
         << "Result base: " << result_base << "\n"
         << "Main report: " << output_file << "\n"
         << "SCF report: " << result_base << ".scf.tex\n"
         << "Angular report: " << result_base << ".angular.tex\n"
         << "Properties report: " << result_base << ".properties.tex\n"
         << "OPT report: " << result_base << ".opt.tex\n"
         << "Timers report: " << result_base << ".timers.tex\n"
         << "Conditions report: " << result_base << ".conditions.tex\n"
         << "Energy: " << result_base << ".energy.csv\n"
         << "Timers: " << result_base << ".timers.csv\n"
         << "Convergence and certification: " << result_base << ".certification.csv\n"
         << "Checkpoint (initial/final fields and geometry trajectory): " << result_base << ".agvchk\n";
    }
    cout << "AGAVE RESULT MANIFEST: " << manifest_name << endl;
  }
  if(save_all) {
    string error;
    if(qm->results.SaveAll(result_base,input_file,save_all_zip,"",&error)) cout << "SAVE_ALL: " << result_base << "_resultados" << (save_all_zip?" (+ .zip)":"") << endl;
    else cout << "SAVE_ALL: " << error << endl;
  }

}

// ADPT en batch: energia de enlace por respuesta lineal y traza de la Fukui por especie.
// HOMO/LUMO o numeros de orbital (1 = primero); escribe <base>_adpt.csv
bool JobManager::RunADPT(const char* base)
{
  if (!qm->adft) { cout << "ADPT needs an ADFT reference (SCF Dirac-VWN or another ADFT method)." << endl; return false; }
  const int is=sys->FindSpeciesIndex(adpt_type);
  if (is<0) { cout << "ADPT: requested species does not exist." << endl; return false; }
  Species* sp=sys->species[is];
  qm->PrepareForADPT();
  if (!qm->adpt) return false;   // PrepareForADPT ya dijo por que
  // atomo (desde 1) de cada bloque de hartree; 0 si la especie no tiene centro
  auto centre=[&](Species* q){ return q->hydrogen_hartree_block ? q->hydrogen_atom_index+1 : 0; };
  int blocks=0;
  for (size_t js=0;js<sys->species.size();js++) blocks+=(sys->species[js]->hydrogen_hartree_block && adpt_type==HYDROGEN);
  if (blocks) cout << "ADPT: the perturbed HYDROGEN is atom " << centre(sp) << endl;
  if (blocks>1) cout << "ADPT WARNING: " << blocks << " quantum H; only atom " << centre(sp) << " (the first) is perturbed." << endl;
  bool converged=true;
  ofstream out((string(base)+"_adpt.csv").c_str());
  out << "species,spin,orbital,role,eps_Eh,koopmans_eV,adpt_binding_Eh,adpt_binding_eV,fukui_species,fukui_trace,eta_homo_alpha_Eh,eta_homo_beta_Eh,atom,fukui_atom,response,kernel_rho_min\n";
  stringstream ss(adpt_orbitals);string t;
  string words=","+string(adpt_orbitals)+",";
  for (char& c:words) c=toupper(c);
  double homo_e=0.0,lumo_e=0.0;bool have_homo=false,have_lumo=false;
  while (getline(ss,t,','))
  {
    int orb;string role;
    if (strcasecmp(t.c_str(),"HOMO")==0) { orb=sp->npart[adpt_spin]-1; role="HOMO"; }
    else if (strcasecmp(t.c_str(),"LUMO")==0) { orb=sp->npart[adpt_spin]; role="LUMO"; }
    else { orb=atoi(t.c_str())-1; role=orb<sp->npart[adpt_spin]?"occupied":"virtual"; }
    if (orb<0 || orb>=sp->nmo[adpt_spin]) { cout << "ADPT: orbital " << t << " out of range." << endl; converged=false; continue; }
    const bool word=(role=="HOMO" || role=="LUMO");
    const bool keep=word || words.find(orb<sp->npart[adpt_spin]?",HOMO,":",LUMO,")==string::npos;
    // un orbital suelto calcula sus campos y luego devuelve los de HOMO/LUMO
    struct Kept { Matrix* m; int st; double soft; };
    vector<Kept> held;
    const int side=sp->npart[adpt_spin]>orb ? 0 : 1;
    for (size_t js=0;!keep && js<sys->species.size();js++)
    {
      Species* q=sys->species[js];
      Matrix*& m=side ? q->FUKUIR : q->FUKUIL;
      held.push_back({m,q->response_status[side],q->global_softness}); m=0;
    }
    const auto restore=[&](){
      for (size_t js=0;js<held.size();js++)
      {
        Species* q=sys->species[js];
        Matrix*& m=side ? q->FUKUIR : q->FUKUIL;
        delete m; m=held[js].m; q->response_status[side]=held[js].st; q->global_softness=held[js].soft;
      }
    };
    double value=0.0;
    const double eps = sp->IsROKS() ? sp->ROKSOrbitalEnergy(adpt_spin,orb) : sp->moe[adpt_spin][orb];   // ROKS: Fock real del espin, no la K efectiva
    const bool ok=qm->ParticleBindingEnergy(adpt_type,adpt_spin,orb,&value);
    converged=converged && ok;
    const bool hole=(sp->npart[adpt_spin]>orb);
    for (size_t js=0;js<sys->species.size();js++)   // sin converger no se guarda el campo, solo que no certifica
    {
      Species* q=sys->species[js];
      q->response_status[2]=ok?1:2;
      q->response_status[hole?0:1]=ok?1:2;
      if (ok) continue;
      Matrix*& m=hole ? q->FUKUIL : q->FUKUIR;
      delete m; m=0;
    }
    if (!ok && qm->adpt->converged) { cout << "ADPT " << role << " orbital " << orb+1 << ": FAILED, not written" << endl; restore(); continue; }
    if (role=="HOMO") { homo_e=value; have_homo=ok; }
    if (role=="LUMO") { lumo_e=value; have_lumo=ok; }
    for (size_t js=0;js<sys->species.size();js++)
    {
      Species* q=sys->species[js];
      const double tr=qm->adpt->FukuiTrace(js,hole);
      out << TypeNumberToWord(adpt_type) << "," << (adpt_spin?"BETA":"ALPHA") << "," << orb+1 << "," << role << ","
          << setprecision(10) << eps << "," << -HartreeToeV(eps) << ","
          << value << "," << HartreeToeV(value) << "," << TypeNumberToWord(q->type) << "," << tr << ","
          << qm->adpt->Hardness(js,ALPHA) << "," << (q->nspin>1?qm->adpt->Hardness(js,BETA):0.0)
          << "," << centre(sp) << "," << centre(q) << "," << (qm->adpt->converged?"OK":"NOT_CONVERGED") << "," << sys->adpt_kernel_rho_min << "\n";
    }
    // Fukui condensado de Mulliken por atomo (f- si hueco, f+ si particula)
    {
      vector<double> cf;
      qm->adpt->CondensedFukui(sys->FindSpeciesIndex(adpt_type),hole,cf);
      ofstream fo((string(base)+"_adpt_fukui.csv").c_str(),ios::app);
      if (fo.tellp()==0) fo << "orbital,role,kind,atom,element,condensed_fukui,kernel_rho_min,response\n";
      for (int ia=0;ia<(int)cf.size();ia++)
        fo << orb+1 << "," << role << "," << (hole?"f_minus":"f_plus") << "," << ia+1 << ","
           << ELEMENT_NAME[sys->mol->atom[ia]->atomic_number] << "," << setprecision(8) << cf[ia] << "," << sys->adpt_kernel_rho_min << "," << (qm->adpt->converged?"OK":"NOT_CONVERGED") << "\n";
    }
    restore();
    cout << "ADPT " << role << " orbital " << orb+1 << ": binding = " << HartreeToeV(value) << " eV"
         << "  (Koopmans " << -HartreeToeV(eps) << " eV)" << endl;
  }
  if (have_homo && have_lumo)
    cout << "ADPT hardness eta = (I - A)/2 = " << HartreeToeV(0.5*(homo_e-lumo_e)) << " eV  (I=" << HartreeToeV(homo_e)
         << ", A=" << HartreeToeV(lumo_e) << ")" << endl;
  out.close();
  if (sys->adpt_kernel_rho_min>0.0) cout << "ADPT kernel: f_xc smoothed below ADPT_KERNEL_RHO_MIN " << sys->adpt_kernel_rho_min << endl;
  else if (adpt_polar) cout << "WARNING: ADPT_POLARIZABILITY without ADPT_KERNEL_RHO_MIN: alpha can jump with the geometry (1e-5 removes the jumps in H2; check a second value, diffuse tails are sensitive to it)" << endl;
  if (adpt_polar)
  {
    double al[3][3];
    const bool solved=qm->adpt->Polarizability(al);
    for (size_t js=0;js<sys->species.size();js++) sys->species[js]->response_status[2]=solved?1:2;   // P1 queda con el dipolo z
    if (solved)
    {
      const double mean=(al[0][0]+al[1][1]+al[2][2])/3.0;
      ofstream oa((string(base)+"_adpt_alpha.csv").c_str());
      oa << "i,j,alpha_au,kernel_rho_min\n";
      for (int i=0;i<3;i++) for (int j=0;j<3;j++) oa << "xyz"[i] << ',' << "xyz"[j] << ',' << setprecision(8) << al[i][j] << ',' << sys->adpt_kernel_rho_min << "\n";
      cout << "ADPT polarizability (a.u.): xx=" << al[0][0] << " yy=" << al[1][1] << " zz=" << al[2][2]
           << " mean=" << mean << endl;
    }
    else converged=false;
  }
  {
    // el agvchk se escribio al cerrar el scf: se reescribe con los campos de respuesta
    const int is=sys->FindSpeciesIndex(adpt_type);
    if (is>=0 && have_homo && have_lumo && homo_e-lumo_e>1.0e-12) sys->species[is]->global_softness=1.0/(homo_e-lumo_e);
    qm->results.settings["response_fields"]=string(TypeNumberToWord(adpt_type))+" "+(adpt_spin?"BETA ":"ALPHA ")+adpt_orbitals+(adpt_polar?" polarizability":"");
    string error;
    if (!Checkpoint::Save(qm,(string(result_base)+".agvchk").c_str(),&error)) cerr << "Output warning: " << error << endl;
  }
  return converged;
}
