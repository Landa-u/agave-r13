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
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <strings.h>
#include <cctype>

#include <iostream>
#include <fstream>
#include <sstream>
#include <iomanip>
#include <limits>
#include <algorithm>
#include <cmath>

#include <Array.h>
#include <Atom.h>
#include <Basis.h>
#include <Global.h>
#include <Integrator.h>
#include <Matrix.h>
#include <Set.h>
#include <Shell.h>
#include <Species.h>
#include <Structure.h>
#include <Symmetry.h>
#include <System.h>
#include <Time.h>

/*
#include <ADPT.h>
#include <Units.h>
*/

using namespace std;

namespace
{
string ExistingFile(const vector<string>& candidates)
{
  for (size_t i=0;i<candidates.size();i++)
  {
    if (candidates[i].empty()) continue;
    ifstream test(candidates[i].c_str());
    if (test.good()) return candidates[i];
  }
  return string();
}

string SiblingFile(const char *path,const char *name)
{
  if (!path || !name) return string();
  string value(path);
  const size_t slash=value.find_last_of("/\\");
  if (slash==string::npos) return string(name);
  return value.substr(0,slash+1)+name;
}

string FindAuxiliaryLibrary()
{
  vector<string> candidates;
  const char *direct=getenv("AGAVE_AUXIS");
  const char *direct2=getenv("AGAVE_AUXIS_FILE");
  if (direct) candidates.push_back(direct);
  if (direct2) candidates.push_back(direct2);
  candidates.push_back(SiblingFile(getenv("AGAVE_BASIS"),"AUXIS"));
  candidates.push_back(SiblingFile(getenv("AGAVE_BASIS_FILE"),"AUXIS"));
  candidates.push_back("./AUXIS");
  candidates.push_back("../AUXIS");
  candidates.push_back("/usr/local/AUXIS");
  return ExistingFile(candidates);
}
}

System::System()
{
  field_revision=1;
  mol = new Structure();
  gaussi = new Integrator();
  charges = 0;
  auxis_unique = 0;
  symmetry = 0;
  G = 0;
  GI = 0;
  auxiliary_basis_name="GENERATED";
  proton_basis_placement="LEGACY_PROTON_CENTER";
  quantum_hydrogens_mode="NONE";
  proton_fixed_template="N";
  hydrogen_wavefunction="HARTREE_PRODUCT";
  quantum_hydrogen_selectors.clear();
  quantum_hydrogen_owners.clear();
  active_hydrogen_model=false;
  active_method="Hartree-Fock";
  active_epc_functional="NONE";
  auxiliary_library_path=FindAuxiliaryLibrary();
  auxiliary_metric_threshold=1.0e-8;
  adpt_kernel_rho_min=0.0;
  g_solve_error=0.0;
  g_threshold=1.0e-12;
  g_matrix_solver="AUTO";
  certify_g_solver=false;
  auxiliary_metric_rank=0;
  auxiliary_metric_smallest_kept=0.0;
  auxiliary_metric_largest=0.0;
  g_matrix_condition=0.0;
  g_reconstruction_error=0.0;
  metric_shell_pairs_evaluated=0;
  metric_integrals_evaluated=0;
  metric_build_seconds=0.0;
};

System::~System()
{
  ClearSCFData();
  delete[] charges;
  delete gaussi;
  delete mol;
}

void System::TouchFieldData()
{
  field_revision++;
}

void System::ClearSCFData()
{
  TouchFieldData();
  for (size_t i=0;i<species.size();i++) delete species[i];
  species.clear();
  delete auxis_unique; auxis_unique = 0;
  delete G; G = 0;
  delete GI; GI = 0;
}




void System::ReadFile(const char*filename,const char*fmt)
{
	/*
  if ( strcasecmp( fmt , "ASC" ) == 0 )
  {
    ReadASC(filename);
    return;
  }
  */

  // Load structure
  mol->ReadFile(filename,fmt);
  TouchFieldData();

  if ( strcasecmp( fmt , "XYZ" ) == 0 ) return;
  // if ( strcasecmp( fmt , "PIE" ) == 0 ) return;


  if ( strcasecmp( fmt , "AGV" ) == 0 )
  {
    ReadAGV(filename);
  }
  else if ( strcasecmp( fmt , "D2K" ) == 0 )
  {
    ReadD2K(filename);
  }

  for (int is=0;is<(signed)species.size();is++)
    species[is]->ReadFile(filename,fmt,is);

};

void System::WriteFile(const char*filename,const char*fmt)
{
  ofstream f(filename);
  if ( strcasecmp( fmt , "XYZ" ) != 0 ) f << " "<<endl;
  f.close();

  mol->WriteFile(filename);
  if ( strcasecmp( fmt , "XYZ" ) == 0 ) return;

  f = ofstream(filename,ios::app);
  f << "Agave input file "<<endl;
  f << "Number of species: "<<species.size()<<endl;
  f.close();

  for (int is=0;is<(signed)species.size();is++)
    species[is]->WriteFile(filename,is);

};

bool System::PrepareForSCF(vector<Species*> winspecies,bool print,bool prepare_fitting)
{
  size_t ispec;
  preparation_error.clear();
  if (!ValidateProtonConfiguration(winspecies,preparation_error))
  {
    cerr << "PROTON CONFIGURATION ERROR: " << preparation_error << endl;
    return false;
  }

  if (!mol || mol->Natom()<1)
  {
    cout << "ERROR: cannot prepare SCF without a valid geometry" << endl;
    return false;
  }
  for (int i=0;i<mol->Natom();i++)
  {
    Atom *a=mol->atom[i];
    if (!a || a->atomic_number<1 || a->atomic_number>MAXATNUM ||
        !std::isfinite(a->x) || !std::isfinite(a->y) || !std::isfinite(a->z))
    {
      cout << "ERROR: invalid atom or coordinate at geometry index " << i << endl;
      return false;
    }
    for (int j=0;j<i;j++)
      if (a->Distance(mol->atom[j])<1.0e-8)
      {
        cout << "ERROR: coincident atoms at geometry indices " << j << " and " << i << endl;
        return false;
      }
  }

  // Release matrices/bases from a previous calculation before rebuilding.
  ClearSCFData();

  // Copy configured species.  HARTREE_PRODUCT expands one user-facing
  // HYDROGEN configuration into one independent internal block per owner.
  for (ispec=0;ispec<winspecies.size();ispec++)
  {
    Species *configured=winspecies[ispec];
    if (!configured) continue;
    if (active_hydrogen_model && configured->type==HYDROGEN && HydrogenHartreeProduct())
    {
      for (size_t ih=0;ih<quantum_hydrogen_owners.size();ih++)
      {
        const int ia=quantum_hydrogen_owners[ih];
        Species *block=new Species(this,HYDROGEN);
        block->CopyParameters(configured);
        block->ConfigureHydrogenHartreeBlock((int)ih,ia,mol->atom[ia]->label);
        species.push_back(block);
      }
    }
    else if (configured->ParticleTarget(ALPHA)+configured->ParticleTarget(BETA)>0.0)
    {
      Species *copy=new Species(this,configured->type);
      copy->CopyParameters(configured);
      if (active_hydrogen_model && configured->type==HYDROGEN)
        copy->ConfigureHydrogenSlaterLocal();
      species.push_back(copy);
    }
  }
  if (species.size()<1)
  {
    cout << "TOTAL NUMBER OF PARTICLES IS ZERO!"<<endl;
    return false;
  }

  if (active_hydrogen_model)
    mol->ResetEffectiveNuclearCharges(quantum_hydrogen_owners);
  else
    mol->ResetEffectiveNuclearCharges(QuantumHydrogensAll());

  /* rfm
  symmetry = new Symmetry(this);
  symmetry->PointGroup();
  cout << "POINT GROUP: "<<symmetry->point_group<<endl;
  */

  for (ispec=0;ispec<species.size();ispec++)
    if (!species[ispec]->PrepareForSCF(print))
    {
      ClearSCFData();
      return false;
    }

  if (!prepare_fitting) return true;

  const bool explicit_aux=(strcasecmp(auxiliary_basis_name.c_str(),"AUTO")!=0 &&
                           strcasecmp(auxiliary_basis_name.c_str(),"GENERATED")!=0);
  if (explicit_aux)
  {
    auxiliary_library_path=FindAuxiliaryLibrary();
    if (auxiliary_library_path.empty())
    {
      cout << "ERROR: auxiliary basis " << auxiliary_basis_name
           << " requested but AUXIS was not found. Set AGAVE_AUXIS or place AUXIS beside BASIS." << endl;
      ClearSCFData();
      return false;
    }
    {
      ifstream aux_probe(auxiliary_library_path.c_str()); string aux_line; bool d2k_format=false;
      for (int k=0;k<40 && getline(aux_probe,aux_line);k++)
        if (aux_line.find("AUXILIARY FUNCTION SETS")!=string::npos) d2k_format=true;
      if (d2k_format)
      {
        cout << "ERROR: auxiliary library " << auxiliary_library_path
             << " is in deMon2k AUXIS format, which is not supported; use AUX_BASIS GENERATED." << endl;
        ClearSCFData();
        return false;
      }
    }
    auxis_unique=new Basis(mol);
    // Auxiliary functions are attached to every classical center.  The type
    // argument ELECTRON intentionally selects all atoms in Basis::LoadFromLibrary.
    auxis_unique->ReadLibrary(auxiliary_library_path.c_str(),
                              auxiliary_basis_name.c_str(),ELECTRON);
    if (auxis_unique->nco<1)
    {
      cout << "ERROR: auxiliary basis " << auxiliary_basis_name
           << " contains no functions in " << auxiliary_library_path << endl;
      ClearSCFData();
      return false;
    }
    for (size_t ia=0;ia<auxis_unique->set.size();ia++)
    {
      bool bad=auxis_unique->set[ia]->nco<1;
      for (size_t is=0;is<auxis_unique->set[ia]->shell.size() && !bad;is++)
        for (size_t ip=0;ip<auxis_unique->set[ia]->shell[is]->z.size();ip++)
        { const double z=auxis_unique->set[ia]->shell[is]->z[ip]; if (!std::isfinite(z) || z<=0.0) bad=true; }
      if (bad)
      {
        cout << "ERROR: auxiliary basis " << auxiliary_basis_name << " is invalid for atom " << ia+1 << " in "
             << auxiliary_library_path << endl;
        ClearSCFData();
        return false;
      }
    }
  }
  else
  {
    std::vector<Basis*> generated_aux(species.size(),(Basis*)0);
    size_t common_index=0;
    for (ispec=0;ispec<species.size();ispec++)
    {
      generated_aux[ispec]=new Basis(mol);
      generated_aux[ispec]->GenerateAuxiliary(species[ispec]->basis,gaussi);
      if (species[ispec]->type==ELECTRON) common_index=ispec;
    }
    auxis_unique=generated_aux[common_index];
    for (ispec=0;ispec<species.size();ispec++)
      if (ispec!=common_index) delete generated_aux[ispec];
  }
  // hydrogen: los exponentes nucleares no caben en el auxiliar electronico
  if (active_hydrogen_model)
    for (ispec=0;ispec<species.size();ispec++)
      if (species[ispec]->type==HYDROGEN) auxis_unique->AppendNuclearAuxiliary(species[ispec]->basis,gaussi);
  for (ispec=0;ispec<species.size();ispec++) species[ispec]->auxis=auxis_unique;

  if (print)
    cout << "Common auxiliary basis: " << auxiliary_basis_name
         << "  functions=" << auxis_unique->nco
         << (explicit_aux ? string("  library=")+auxiliary_library_path : string("  generated"))
         << endl;

  for (ispec=0;ispec<species.size();ispec++)
    species[ispec]->PrepareForFitting(print);

  int dabas;

  dabas = auxis_unique->nco;

  if (dabas<1) cout << "NO AUXILIARY FUNCTIONS FOUND"<<endl;
  else
  {
    if (G) delete G;
    if (GI) delete GI;
    //if (GIS) delete GIS;
    G = new Matrix(dabas,dabas);
    GI = new Matrix(dabas,dabas);
    //GIS = new Matrix(dabas,dabas);
    FittingMatrix();
  }
  return true;
};

void System::PrepareForLinearResponse()
{
  for (int is=0;is<(signed)species.size();is++)
    species[is]->PrepareForLinearResponse();
};

bool System::PrepareForRT()
{
  bool res;
  for (size_t is=0;is<species.size();is++)
  {
    res = species[is]->PrepareForRT();
    if (!res) break;
  }
  return res;
};

double System::Energy()
{
  double energy = 0.0;
  for (int is=0;is<(signed)species.size();is++)
    energy += species[is]->Energy();

  // Nuclear repulsion
  double nre = mol->NuclearRepulsionEnergy();
  energy += nre;

  return energy;
}

void System::Dipole(double* dipole)
{
  int i;
  size_t ispec;
  double dt[3];

  for (i=0;i<3;i++)
    dipole[i] = 0.0;

  for (ispec=0;ispec<species.size();ispec++)
  {
    species[ispec]->Dipole(dt);
    for (i=0;i<3;i++)
      dipole[i] += dt[i];
  }

  // Nuclear dipole
  mol->NuclearDipole(dt);
  for (i=0;i<3;i++)
    dipole[i] += dt[i];
}


int System::FindSpeciesIndex(size_t type) const
{
  for (size_t i=0;i<species.size();i++)
    if (species[i] && species[i]->type==type) return (int)i;
  return -1;
}

Species* System::FindSpecies(size_t type) const
{
  int index=FindSpeciesIndex(type);
  return index>=0 ? species[index] : 0;
}

void System::SetAuxiliaryBasis(const char *name)
{
  if (!name || strlen(name)==0) auxiliary_basis_name="GENERATED";
  else auxiliary_basis_name=name;
}

void System::SetAuxiliaryMetricThreshold(double value)
{
  if (value>0.0 && value<1.0) auxiliary_metric_threshold=value;
}

bool System::SetGMatrixSolver(const char* name)
{
  if (!name || strlen(name)==0) { g_matrix_solver="AUTO"; return true; }
  if (strcasecmp(name,"AUTO")==0 || strcasecmp(name,"CHOLESKY")==0 ||
      strcasecmp(name,"EVD")==0 || strcasecmp(name,"SVD")==0)
  {
    g_matrix_solver=name;
    for (size_t i=0;i<g_matrix_solver.size();++i)
      g_matrix_solver[i]=static_cast<char>(toupper(static_cast<unsigned char>(g_matrix_solver[i])));
    return true;
  }
  return false;
}

void System::SetGThreshold(double value)
{
  if (value>0.0) g_threshold=value;
}

void System::SetCertifyGSolver(bool value)
{
  certify_g_solver=value;
}

const char* System::AuxiliaryBasisName() const
{
  return auxiliary_basis_name.c_str();
}

const char* System::AuxiliaryLibraryPath() const
{
  return auxiliary_library_path.c_str();
}

const char* System::GMatrixSolverName() const
{
  return g_matrix_solver.c_str();
}

double System::GThreshold() const
{
  return g_threshold;
}

double System::LinearDependenceTolerance() const
{
  return auxiliary_metric_threshold;
}

bool System::CertifyGSolver() const
{
  return certify_g_solver;
}

bool System::OnlyElectrons()
{
  bool oe;
  size_t ispec;

  oe = true;
  for (ispec=0;ispec<species.size();ispec++)
    if (species[ispec]->type!=ELECTRON)
    {
      oe = false;
      break;
    }

  return oe;
}

void System::FittingMatrix()
{
  Time metric_timer;
  BuildFittingMatrix(G,auxis_unique);
  metric_build_seconds=metric_timer.Seconds();

  const int n=auxis_unique ? auxis_unique->nco : 0;
  auxiliary_metric_rank=0;
  auxiliary_metric_smallest_kept=0.0;
  auxiliary_metric_largest=0.0;
  g_matrix_condition=0.0;
  g_reconstruction_error=0.0;
  g_solve_error=0.0;
  if (n<1 || !G || !GI) return;

  vector<double> eigenvalues(n,0.0);
  Matrix eigenvectors(n,n);
  eigenvectors.Copy(G);
  eigenvectors.Diagonalize(&eigenvalues[0]);
  for (int i=0;i<n;i++)
    auxiliary_metric_largest=max(auxiliary_metric_largest,eigenvalues[i]);
  const double relative_cutoff=(auxiliary_metric_largest>0.0)
                               ? auxiliary_metric_threshold*auxiliary_metric_largest
                               : 0.0;
  const double cutoff=max(g_threshold,relative_cutoff);

  auxiliary_metric_smallest_kept=numeric_limits<double>::infinity();
  for (int mode=0;mode<n;mode++)
  {
    const double value=eigenvalues[mode];
    if (!(value>cutoff) || !std::isfinite(value)) continue;
    auxiliary_metric_rank++;
    auxiliary_metric_smallest_kept=min(auxiliary_metric_smallest_kept,value);
  }
  if (auxiliary_metric_rank==0) auxiliary_metric_smallest_kept=0.0;
  if (auxiliary_metric_smallest_kept>0.0)
    g_matrix_condition=auxiliary_metric_largest/auxiliary_metric_smallest_kept;

  InversionSolver solver=InversionSolver::Cholesky;
  if (strcasecmp(g_matrix_solver.c_str(),"EVD")==0) solver=InversionSolver::EVD;
  else if (strcasecmp(g_matrix_solver.c_str(),"SVD")==0) solver=InversionSolver::SVD;
  else if (strcasecmp(g_matrix_solver.c_str(),"CHOLESKY")==0) solver=InversionSolver::Cholesky;
  else solver=(auxiliary_metric_rank<n) ? InversionSolver::EVD : InversionSolver::Cholesky;   // AUTO: con modos bajo el corte, pseudo-inversa como 2.6.7; Cholesky invierte todo

  Matrix inverse=G->Inverse(solver,cutoff);
  GI->Copy(&inverse);
  GI->Symmetrize();

  if (certify_g_solver)
  {
    Matrix projector(n,n);
    Matrix reconstructed(n,n);
    G->Multiply(GI,&projector,true);
    projector.Multiply(G,&reconstructed,true);
    double err2=0.0;
    for (int i=0;i<n;i++)
      for (int j=0;j<n;j++)
      {
        const double d=reconstructed(i,j)-(*G)(i,j);
        err2+=d*d;
      }
    g_reconstruction_error=std::sqrt(err2);
    cout << "CERTIFY_SOLVER: solver=" << g_matrix_solver
         << " condition=" << g_matrix_condition
         << " reconstruction_error=" << g_reconstruction_error << endl;
  }

  cout << "AUXILIARY METRIC: basis=" << auxiliary_basis_name
       << " solver=" << g_matrix_solver
       << " dimension=" << n
       << " rank=" << auxiliary_metric_rank
       << " g_threshold=" << g_threshold
       << " linear_dependence=" << auxiliary_metric_threshold
       << " absolute_cutoff=" << cutoff
       << " largest=" << auxiliary_metric_largest
       << " smallest_kept=" << auxiliary_metric_smallest_kept << endl;
}

void System::BuildFittingMatrix(Matrix* G,Basis* auxis)
{
  metric_shell_pairs_evaluated=0;
  metric_integrals_evaluated=0;
  int i,ib,is,j,jb,js,lla,llb;
  double ra[3],rb[3];
  double blk[MAXNCO][MAXNCO];
  Shell *sa,*sb;

  int lmax = auxis->LMax();
  int dblk = ((lmax+1)*(lmax+2))/2;

  G->SetZero();

  // Build G matrix
  for (ib=0;ib<(signed)auxis->set.size();ib++)
  {
    ra[0] = auxis->mol->atom[ib]->x;
    ra[1] = auxis->mol->atom[ib]->y;
    ra[2] = auxis->mol->atom[ib]->z;
    for (is=0;is<(signed)auxis->set[ib]->shell.size();is++)
    {
      sa = auxis->set[ib]->shell[is];
      lla = auxis->set[ib]->ll+sa->ll;
      for (jb=0;jb<(signed)auxis->set.size();jb++)
      {
        rb[0] = auxis->mol->atom[jb]->x;
        rb[1] = auxis->mol->atom[jb]->y;
        rb[2] = auxis->mol->atom[jb]->z;
        for (js=0;js<(signed)auxis->set[jb]->shell.size();js++)
        {
          sb = auxis->set[jb]->shell[js];
          llb = auxis->set[jb]->ll+sb->ll;

          gaussi->Interaction2(ra,rb,sa,sb,blk,0);
          metric_shell_pairs_evaluated++;
          metric_integrals_evaluated+=static_cast<long long>(sa->nco)*static_cast<long long>(sb->nco);
          for (i=0;i<sa->nco;i++)
            for (j=0;j<sb->nco;j++)
              G->SetValue(lla+i,llb+j,blk[i][j]);
        }
      }
    }
  }
}

void System::SolveGxb(Array* x)
{
  int dabas;
  Array *tmp;

  dabas = auxis_unique->nco;
  tmp = new Array(dabas);

  tmp->Copy(x);
  tmp->Transform(GI,x);

  // con mermin se refina una copia: aplicarlo lo dejaba en puntos silla simetricos
  Array y(dabas),r(dabas),d(dabas);
  y.Copy(x);
  for (int it=0;it<2;it++)
  {
    for (int i=0;i<dabas;i++)
    {
      long double s=tmp->Value(i);
      for (int j=0;j<dabas;j++) s-=(long double)(*G)(i,j)*y.Value(j);
      r.SetValue(i,double(s));
    }
    r.Transform(GI,&d);
    y.Add(&d);
  }
  if (g_refine) x->Copy(&y);
  // si la segunda correccion no es despreciable el scf no certifica
  const double x2=x->SumProduct(x),e=x2>0.0 ? std::sqrt(d.SumProduct(&d)/x2) : 0.0;
  if (!(e<G_SOLVE_LIMIT) && g_solve_error<G_SOLVE_LIMIT)
    cerr << "WARNING: density fitting solve is not reliable (relative correction " << e
         << "); raise AUX_METRIC_THRESHOLD or change the auxiliary basis" << endl;
  if (!(e<=g_solve_error)) g_solve_error=e;

  delete tmp;
}


void System::ReadAGV(const char*filename)
{
  char line[MAXSTR];
  int nspec;

  ifstream f(filename);
  if ( f.fail() )
  {
    cout<<__FILE__<<__LINE__<<"Error opening file"<<endl;
    return;
  };

  nspec = 0;
  while (f.getline(line,MAXSTR))
  {
    int sindex = -1;
    string stringLine=line;
    sindex=stringLine.find("Number of species: ");
    if((sindex>=0)&&(sindex<(signed)stringLine.size()))
    {
      nspec = atoi(&line[19]);
      break;
    }
  }

  f.close();
};

void System::ReadD2K(const char*filename)
{
  char line[MAXSTR];
  int nspec;

  ifstream f(filename);
  if ( f.fail() )
  {
    cout<<__FILE__<<__LINE__<<"Error opening file"<<endl;
    return;
  };

  species.clear();
  nspec = 0;
  while (f.getline(line,MAXSTR))
  {
    int sindex = -1;
    string stringLine=line;
    sindex=stringLine.find(" NUMBER OF TYPES OF QUANTUM PARTICLES: ");
    if ((sindex>=0)&&(sindex<(signed)stringLine.size()))
    {
      nspec = atoi(&line[39]);

      species.push_back( new Species(this,ELECTRON) );
      for (int ispec=0;ispec<nspec;ispec++)
        species.push_back( new Species(this,PROTON) );  //FIXME: Not always H+
      break;
    }
  }

  f.close();
};

void System::EvaluateCharges(char* popan, int type, bool response)
{
  int i,ig;

  if (charges) delete[] charges;
  charges = new double[mol->Natom()];

  for (i=0;i<mol->Natom();i++)
    if (type<0) charges[i] = mol->atom[i]->zeff;
    else charges[i] = 0.0;

    double *spec_charges;
    spec_charges = new double[mol->Natom()];

    for (int ispec=0;ispec<(signed)species.size();ispec++)
    {
      if ((species[ispec]->type==type)||(type<0))
      {
        species[ispec]->EvaluateCharges(spec_charges,popan,response);
        for (i=0;i<mol->Natom();i++)
          charges[i] += spec_charges[i];
      }
    }

    delete[] spec_charges;
  //}
}

double System::GetAtomCharge(int id)
{
  double ret;

  ret = 0.0;

  if (id>=0&&id<mol->Natom())
    if (charges) ret = charges[id];

  return ret;
}

bool System::SetProtonBasisPlacement(const char *value)
{
  if (!value) return false;
  if (strcasecmp(value,"LEGACY_PROTON_CENTER")==0) proton_basis_placement="LEGACY_PROTON_CENTER";
  else if (strcasecmp(value,"FIXED_PROTON_H")==0) proton_basis_placement="FIXED_PROTON_H";
  else return false;
  return true;
}
bool System::SetQuantumHydrogens(const char *value)
{
  if (!value) return false;
  vector<string> values(1,value);
  return SetQuantumHydrogens(values);
}
bool System::SetQuantumHydrogens(const vector<string>& values)
{
  if (values.empty()) return false;
  quantum_hydrogen_selectors.clear();
  quantum_hydrogen_owners.clear();
  if (values.size()==1 && strcasecmp(values[0].c_str(),"NONE")==0)
  {
    quantum_hydrogens_mode="NONE";
    return true;
  }
  if (values.size()==1 && strcasecmp(values[0].c_str(),"ALL")==0)
  {
    quantum_hydrogens_mode="ALL";
    quantum_hydrogen_selectors.push_back("ALL");
    return true;
  }
  for (size_t i=0;i<values.size();i++)
  {
    if (values[i].empty() || strcasecmp(values[i].c_str(),"ALL")==0 ||
        strcasecmp(values[i].c_str(),"NONE")==0) return false;
    quantum_hydrogen_selectors.push_back(values[i]);
  }
  ostringstream joined;
  for (size_t i=0;i<values.size();i++) joined << (i?" ":"") << values[i];
  quantum_hydrogens_mode=joined.str();
  return true;
}
bool System::SetHydrogenWavefunction(const char *value)
{
  if (!value) return false;
  if (strcasecmp(value,"HARTREE_PRODUCT")==0) hydrogen_wavefunction="HARTREE_PRODUCT";
  else if (strcasecmp(value,"SLATER_LOCAL")==0) hydrogen_wavefunction="SLATER_LOCAL";
  else return false;
  return true;
}
bool System::SetProtonFixedTemplate(const char *value)
{
  if (!value || strcasecmp(value,"N")!=0) return false;
  proton_fixed_template="N";
  return true;
}
const char* System::ProtonBasisPlacement() const { return proton_basis_placement.c_str(); }
const char* System::QuantumHydrogensMode() const { return quantum_hydrogens_mode.c_str(); }
const char* System::ProtonFixedTemplate() const { return proton_fixed_template.c_str(); }
const char* System::HydrogenWavefunction() const { return hydrogen_wavefunction.c_str(); }
bool System::QuantumHydrogensAll() const { return quantum_hydrogens_mode=="ALL"; }
bool System::FixedProtonOnH() const { return proton_basis_placement=="FIXED_PROTON_H"; }
bool System::HydrogenModelActive() const { return active_hydrogen_model; }
bool System::HydrogenHartreeProduct() const { return hydrogen_wavefunction=="HARTREE_PRODUCT"; }
bool System::HydrogenSlaterLocal() const { return hydrogen_wavefunction=="SLATER_LOCAL"; }

bool System::ResolveQuantumHydrogenOwners(string& error)
{
  quantum_hydrogen_owners.clear();
  if (!mol) { error="HYDROGEN requires a geometry"; return false; }
  if (quantum_hydrogens_mode=="NONE") return true;
  if (QuantumHydrogensAll())
  {
    for (int i=0;i<mol->Natom();i++)
      if (mol->atom[i]->atomic_number==1) quantum_hydrogen_owners.push_back(i);
  }
  else
  {
    vector<bool> used(mol->Natom(),false);
    for (size_t is=0;is<quantum_hydrogen_selectors.size();is++)
    {
      const string token=quantum_hydrogen_selectors[is];
      char *end=0;
      const long numeric=strtol(token.c_str(),&end,10);
      int match=-1,matches=0;
      if (end && *end=='\0')
      {
        match=(int)numeric-1; // Input indices are one-based.
        matches=(match>=0 && match<mol->Natom()) ? 1 : 0;
      }
      else
        for (int ia=0;ia<mol->Natom();ia++)
          if (strcasecmp(token.c_str(),mol->atom[ia]->label)==0)
          { match=ia; matches++; }
      if (matches!=1 || match<0 || match>=mol->Natom())
      { error="QUANTUM_HYDROGENS selector '"+token+"' is missing or ambiguous"; return false; }
      if (mol->atom[match]->atomic_number!=1)
      { error="QUANTUM_HYDROGENS selector '"+token+"' does not identify H"; return false; }
      if (used[match])
      { error="QUANTUM_HYDROGENS selector '"+token+"' is duplicated"; return false; }
      used[match]=true;
      quantum_hydrogen_owners.push_back(match);
    }
  }
  if (quantum_hydrogen_owners.empty())
  { error="QUANTUM_HYDROGENS selected no hydrogen atoms"; return false; }
  return true;
}

vector<int> System::QuantumHydrogenOwners() const
{
  return quantum_hydrogen_owners;
}

bool System::ValidateProtonConfiguration(const vector<Species*>& configured,string& error)
{
  error.clear();
  active_hydrogen_model=false;
  int proton_particles=0,hydrogen_particles=0;
  for (size_t i=0;i<configured.size();i++) if (configured[i])
  {
    if (configured[i]->type==PROTON) proton_particles+=configured[i]->TotalNumberOfParticles();
    if (configured[i]->type==HYDROGEN) hydrogen_particles+=configured[i]->TotalNumberOfParticles();
  }
  if (proton_particles>0 && hydrogen_particles>0)
  {
    error="PROTON and HYDROGEN multicomponent models are mutually exclusive. Choose either the global PROTON model or the geometry-centered HYDROGEN model.";
    return false;
  }
  if (FixedProtonOnH() && !QuantumHydrogensAll())
    error="FIXED_PROTON_H requires QUANTUM_HYDROGENS ALL (select All classical H).";
  if (!error.empty()) return false;
  if (FixedProtonOnH())
  {
    if (!mol) { error="Quantum hydrogens require a geometry."; return false; }
    int nh=0,np=proton_particles+hydrogen_particles,active=(proton_particles>0)+(hydrogen_particles>0);
    for (int i=0;i<mol->Natom();i++) nh+=(mol->atom[i]->atomic_number==1);
    if (np!=nh || nh==0) error="Legacy FIXED_PROTON_H requires particle count equal to all classical H.";
    else if (active!=1) error="Legacy FIXED_PROTON_H requires one active positive species.";
    else if (strcasecmp(active_method.c_str(),"Hartree-Fock")!=0)
      error="Legacy FIXED_PROTON_H is enabled for direct Hartree-Fock only.";
    if (error.empty()) ResolveQuantumHydrogenOwners(error);
    return error.empty();
  }
  if (quantum_hydrogens_mode=="NONE")
  {
    if (hydrogen_particles>0)
      error="HYDROGEN is geometry-centered: select QUANTUM_HYDROGENS before assigning particles.";
    return error.empty();
  }
  if (proton_particles>0)
  {
    error="PROTON and HYDROGEN multicomponent models are mutually exclusive. Choose either the global PROTON model or the geometry-centered HYDROGEN model.";
    return false;
  }
  if (!ResolveQuantumHydrogenOwners(error)) return false;
  active_hydrogen_model=true;
  const char *epc=active_epc_functional.c_str();
  const bool no_epc=strcasecmp(epc,"NONE")==0 || strcasecmp(epc,"OFF")==0;
  const bool epc17=strcasecmp(epc,"EPC17-2")==0 || strcasecmp(epc,"EPC17")==0;
  const bool hf=strcasecmp(active_method.c_str(),"Hartree-Fock")==0;
  if (!(hf && no_epc) && !(strncasecmp(active_method.c_str(),"Dirac",5)==0 && (no_epc || epc17)))
    error="HYDROGEN supports Hartree-Fock without EPC, or ADFT (Dirac-*) with EPC NONE or EPC17-2.";
  else if (HydrogenSlaterLocal() && !hf)
    error="SLATER_LOCAL is available with Hartree-Fock only; its ADFT SCF does not converge. Use HARTREE_PRODUCT.";
  else if (HydrogenHartreeProduct() && hydrogen_particles!=0)
    error="HARTREE_PRODUCT obtains one particle from each selected H; omit GAS HYDROGEN occupations.";
  else if (HydrogenSlaterLocal() && hydrogen_particles!=(int)quantum_hydrogen_owners.size())
    error="SLATER_LOCAL requires Nalpha(H)+Nbeta(H) equal to selected quantum hydrogens.";
  if (const char *q=getenv("AGAVE_HYDROGEN_OCC"))
  {
    char *end=0;
    const double v=strtod(q,&end);
    if (end==q || *end || !(v>=0.0 && v<=1.0)) error="AGAVE_HYDROGEN_OCC must be a number from 0 to 1.";
    else if (!HydrogenHartreeProduct()) error="AGAVE_HYDROGEN_OCC needs HARTREE_PRODUCT.";
  }
  return error.empty();
#if 0
  if (!mol) { error="Quantum hydrogens require a geometry."; return false; }
  int nh=0,nn=0,np=0,proton_species=0;
  for (int i=0;i<mol->Natom();i++)
  {
    nh+=(mol->atom[i]->atomic_number==1);
    nn+=(mol->atom[i]->atomic_number==7);
  }
  for (size_t i=0;i<configured.size();i++)
    if (configured[i] && (configured[i]->type==PROTON || configured[i]->type==HYDROGEN))
    {
      const int count=configured[i]->TotalNumberOfParticles();
      np+=count;
      proton_species+=(count>0);
    }
  if (np!=nh || nh==0)
    error="QUANTUM_HYDROGENS ALL requires Np_alpha + Np_beta == number of classical H; no subsets or fallback are supported.";
  else if (proton_species!=1)
    error="QUANTUM_HYDROGENS ALL requires one active PROTON or HYDROGEN species, not two distinguishable proton groups.";
  else if (nn!=1 || (nh!=3 && nh!=4) || mol->Natom()!=nh+1)
    error="This quantum-hydrogen stage supports one N and three or four H (NH3/NH4+) only.";
  else if (strcasecmp(active_method.c_str(),"Hartree-Fock")!=0)
    error="QUANTUM_HYDROGENS ALL is enabled for direct Hartree-Fock only; ADFT is not certified in this stage.";
  return error.empty();
#endif
}

int System::GhostHydrogenCount() const
{
  int count=0;
  if (mol) for (int i=0;i<mol->Natom();i++)
    count+=(mol->atom[i]->atomic_number==1 && mol->atom[i]->zeff==0.0);
  return count;
}

double System::TotalSystemCharge() const
{
  double charge=0.0;
  if (mol) for (int i=0;i<mol->Natom();i++) charge+=mol->atom[i]->zeff;
  for (size_t i=0;i<species.size();i++)
    for (int s=0;s<species[i]->nspin;s++) charge+=species[i]->Charge()*species[i]->ParticleTarget(s);
  return charge;
}

void System::WriteProtonSettings(std::ostream& out) const
{
  out << "Proton basis placement: " << ProtonBasisPlacement() << "\n"
      << "Quantum hydrogens: " << QuantumHydrogensMode() << "\n"
      << "Positive multicomponent model: " << (HydrogenModelActive()?"HYDROGEN":"PROTON_OR_NONE") << "\n"
      << "Hydrogen wavefunction: " << HydrogenWavefunction() << "\n"
      << "Proton fixed template: " << ProtonFixedTemplate() << "\n"
      << "Ghost H count: " << GhostHydrogenCount() << "\n"
      << "Total system charge (effective nuclei + quantum species): " << TotalSystemCharge() << "\n";
  if (HydrogenModelActive() && getenv("AGAVE_HYDROGEN_OCC"))
    out << "WARNING: AGAVE_HYDROGEN_OCC=" << getenv("AGAVE_HYDROGEN_OCC") << " sets a fractional occupation on the first quantum H (test only).\n";
  for (size_t i=0;i<species.size();i++)
    if (species[i]->basis && (species[i]->type==PROTON || species[i]->type==HYDROGEN))
      out << "Proton functions: " << species[i]->basis->nco << "  Template hash: "
          << species[i]->basis->proton_template_hash << "\n";
}

bool System::WriteProtonBasisCenters(const char *filename,const string& calculation_id) const
{
  ofstream out(filename);
  if (!out.good()) return false;
  out << "calculation_id,placement_policy,quantum_hydrogens_mode,template_element,classical_atom_index,classical_atom_label,x_bohr,y_bohr,z_bohr,shell,angular_momentum,basis_function_index,primitive_exponent,contraction_coefficient\n";
  const auto quote=[](const string& s) {
    string result="\"";
    for (size_t i=0;i<s.size();i++) { if (s[i]=='\"') result+='\"'; result+=s[i]; }
    return result+'\"';
  };
  out << setprecision(17);
  for (size_t is=0;is<species.size();is++)
  {
    const Species *sp=species[is];
    if (!sp->basis || (sp->type!=PROTON && sp->type!=HYDROGEN)) continue;
    for (size_t ia=0;ia<sp->basis->set.size();ia++)
    {
      const Set *set=sp->basis->set[ia];
      const Atom *atom=sp->basis->mol->atom[ia];
      for (size_t ish=0;ish<set->shell.size();ish++)
      {
        const Shell *sh=set->shell[ish];
        for (int f=0;f<sh->nco;f++) for (size_t ip=0;ip<sh->z.size();ip++)
          out << quote(calculation_id) << ',' << ProtonBasisPlacement() << ','
              << QuantumHydrogensMode() << ',' << (QuantumHydrogensAll()?ProtonFixedTemplate():"NONE") << ','
              << ia << ',' << quote(atom->label) << ',' << atom->x << ',' << atom->y << ',' << atom->z << ','
              << ish << ',' << sh->l << ',' << set->ll+sh->ll+f << ',' << sh->z[ip] << ','
              << (sh->input_d.size()==sh->z.size()?sh->input_d[ip]:sh->d[ip]) << '\n';
      }
    }
  }
  return out.good();
}
