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
#include <stdlib.h>

#include <iostream>
#include <fstream>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <vector>
#include <memory>

#include <Array.h>
#include <Atom.h>
#include <Basis.h>
#include <ComplexMatrix.h>
#include <ECP.h>
#include <Global.h>
#include <Integrator.h>
#include <Math.h>
#include <Matrix.h>
#include <Set.h>
#include <Shell.h>
#include <Species.h>
#include <Structure.h>
#include <Symmetry.h>
#include <System.h>
#include <Time.h>

#ifdef AGAVE_OPENMP
#include <omp.h>
#endif


namespace
{
typedef std::chrono::steady_clock PhysicalClock;

double ElapsedSeconds(const PhysicalClock::time_point& begin)
{
  return std::chrono::duration<double>(PhysicalClock::now()-begin).count();
}

struct ShellRef
{
  Shell *shell;
  int ll;
  double r[3];
};

struct IntegralBlock { double v[MAXNCO][MAXNCO][MAXNCO][MAXNCO]; };

vector<ShellRef> FlattenShells(Basis *basis)
{
  vector<ShellRef> refs;
  if (!basis || !basis->mol) return refs;
  for (size_t ib=0;ib<basis->set.size();ib++)
  {
    double r[3];
    basis->mol->atom[ib]->Double(r);
    Set *set=basis->set[ib];
    for (size_t is=0;is<set->shell.size();is++)
    {
      ShellRef ref;
      ref.shell=set->shell[is];
      ref.ll=set->ll+ref.shell->ll;
      ref.r[0]=r[0]; ref.r[1]=r[1]; ref.r[2]=r[2];
      refs.push_back(ref);
    }
  }
  return refs;
}

double BlockMaxAbs(const Matrix& p,const ShellRef& a,const ShellRef& b)
{
  double value=0.0;
  for (int i=0;i<a.shell->AOCount();i++)
    for (int j=0;j<b.shell->AOCount();j++)
      value=std::max(value,std::fabs(p(a.ll+i,b.ll+j)));
  return value;
}

double TransformedERI(const IntegralBlock& block,const ShellRef& a,
                      const ShellRef& b,const ShellRef& c,const ShellRef& d,
                      int ia,int jb,int kc,int ld)
{
  if (!a.shell->spherical && !b.shell->spherical &&
      !c.shell->spherical && !d.shell->spherical)
    return block.v[ia][jb][kc][ld];
  double value=0.0;
  for (int i=0;i<a.shell->nco;i++)
  {
    const double ai=a.shell->AOExpansion(ia,i); if (ai==0.0) continue;
    for (int j=0;j<b.shell->nco;j++)
    {
      const double bj=b.shell->AOExpansion(jb,j); if (bj==0.0) continue;
      for (int k=0;k<c.shell->nco;k++)
      {
        const double ck=c.shell->AOExpansion(kc,k); if (ck==0.0) continue;
        for (int l=0;l<d.shell->nco;l++)
        {
          const double dl=d.shell->AOExpansion(ld,l); if (dl!=0.0)
            value+=ai*bj*ck*dl*block.v[i][j][k][l];
        }
      }
    }
  }
  return value;
}

double TransformedOneBody(double **block,const Shell *a,const Shell *b,
                          int ia,int jb)
{
  if (!a->spherical && !b->spherical) return block[ia][jb];
  double value=0.0;
  for (int i=0;i<a->nco;i++)
  {
    const double ai=a->AOExpansion(ia,i); if (ai==0.0) continue;
    for (int j=0;j<b->nco;j++)
    {
      const double bj=b->AOExpansion(jb,j);
      if (bj!=0.0) value+=ai*bj*block[i][j];
    }
  }
  return value;
}

void AddCoulombBlock(const ShellRef& a,const ShellRef& b,
                     const ShellRef& c,const ShellRef& d,
                     const IntegralBlock& block,const Matrix& density,
                     Matrix *target,double source_factor)
{
  for (int k=0;k<c.shell->AOCount();k++)
    for (int l=0;l<d.shell->AOCount();l++)
    {
      const double p=source_factor*density(c.ll+k,d.ll+l);
      for (int i=0;i<a.shell->AOCount();i++)
        for (int j=0;j<b.shell->AOCount();j++)
          target->ShiftValue(a.ll+i,b.ll+j,
            TransformedERI(block,a,b,c,d,i,j,k,l)*p);
    }
}

void AddExchangeBlock(const ShellRef& a,const ShellRef& b,
                      const ShellRef& c,const ShellRef& d,
                      const IntegralBlock& block,Species *sp,
                      vector<Matrix*> &target)
{
  for (int k=0;k<c.shell->AOCount();k++)
    for (int l=0;l<d.shell->AOCount();l++)
      for (int i=0;i<a.shell->AOCount();i++)
        for (int j=0;j<b.shell->AOCount();j++)
          for (int spin=0;spin<sp->ActiveSpinBlocks();spin++)
          {
            const double p=-(*sp->P[spin])(c.ll+k,b.ll+j);
            target[spin]->ShiftValue(a.ll+i,d.ll+l,
              TransformedERI(block,a,b,c,d,i,j,k,l)*p);
          }
}
}

const char* AgaveBasisLibraryPath()
{
  static char path[MAXSTR];
  const string packaged=AgavePackagedBasisPath();
  const char* candidates[5];
  candidates[0] = getenv("AGAVE_BASIS");
  candidates[1] = getenv("AGAVE_BASIS_FILE");
  candidates[2] = "./BASIS";
  candidates[3] = "../BASIS";
  candidates[4] = packaged.c_str();

  for (int i=0;i<5;i++)
  {
    if (!candidates[i]) continue;
    ifstream f(candidates[i]);
    if (f.good())
    {
      strncpy(path,candidates[i],MAXSTR-1);
      path[MAXSTR-1] = '\0';
      return path;
    }
  }

  strncpy(path,packaged.empty()?"data/BASIS":packaged.c_str(),MAXSTR-1);
  path[MAXSTR-1] = '\0';
  return path;
}

Species::Species(System *isys,size_t itype)
{
  sys = isys;
  mol = sys->mol;
  type = itype;
  nspin = 2;
  restricted_spin = false;
  hydrogen_hartree_block=false;
  hydrogen_slater_local=false;
  hydrogen_center_id=-1;
  hydrogen_atom_index=-1;
  hydrogen_atom_label.clear();
  schwarz_nshell=0;
  schwarz_bounds.clear();
  integral_quartets_evaluated=0;
  integral_quartets_screened=0;
  integral_bound_evaluations=0;
  three_center_fit_shell_triples=0;
  three_center_fit_integrals=0;
  three_center_fock_shell_triples=0;
  three_center_fock_integrals=0;
  coulomb_quartets_evaluated=0;
  exchange_quartets_evaluated=0;
  time_fitting_vector=0.0;
  time_fitting_solve=0.0;
  time_coulomb_build=0.0;
  time_exchange_build=0.0;
  time_three_center_fock_build=0.0;
  time_one_body_build=0.0;
  time_spherical_transform=0.0;
  time_spherical_transform_one_body=0.0;

  // Initialize NULL fields
  condensed = 0;
  auxis = 0;
  ecp = 0;

  S = 0;
  nullity=0;
  T = 0;
  V = 0;
  X = 0;
  H = 0;
  strcpy(guess,"Core");
  for (int ispin=0;ispin<nspin;ispin++)
  {
    npart[ispin] = 0;
    frac[ispin] = 0.0;
    nmo[ispin] = 0;
    F[ispin] = 0;
    C[ispin] = 0;
    P[ispin] = 0;
    Kexact[ispin] = 0;
    density_change[ispin] = 0.0;
    density_change_max[ispin] = 0.0;

    F1[ispin] = 0;
    P1[ispin] = 0;

    x[ispin] = 0;
    z[ispin] = 0;

    x1[ispin] = 0;
    z1[ispin] = 0;

    Fcur[ispin] = 0;
    Fold[ispin] = 0;
    Fnew[ispin] = 0;
    Fmid[ispin] = 0;
    Pcur[ispin] = 0;
    Pold[ispin] = 0;
    Pnew[ispin] = 0;
    for (int i=0;i<MAXSTO;i++)
    {
      oo[ispin][i]=0.0;
      moe[ispin][i]=0.0;
    }
  }

  // Initialize pointer to basis SALCs matrix
  U = 0;
  Uaux = 0;

  // Dipole matrices
  D[0] = 0;
  D[1] = 0;
  D[2] = 0;

  // Fukui functions (change associated to 1 loss of same type)
  FUKUIL = 0;
  FUKUIR = 0;

  strcpy(basisname,"TZVP");
  basis = new Basis(mol);

  // Pseudopotentials
  strcpy(ppname,"NONE");
  ecp = 0;
  pps = new Basis(mol);
};

Species::~Species()
{
  delete basis;
  delete pps;
  delete S;
  delete T;
  delete V;
  delete X;
  delete H;
  delete U;
  delete Uaux;
  delete ecp;
  delete[] condensed;
  delete FUKUIL;
  delete FUKUIR;
  for (int i=0;i<3;i++) delete D[i];
  for (size_t i=0;i<Jfrom.size();i++) delete Jfrom[i];
  Jfrom.clear();
  for (int i=0;i<MAXSPIN;i++)
  {
    delete F[i]; delete C[i]; delete P[i]; delete Kexact[i];
    delete F1[i]; delete P1[i];
    delete x[i]; delete z[i]; delete x1[i]; delete z1[i];
    delete Fcur[i]; delete Fold[i]; delete Fnew[i]; delete Fmid[i];
    delete Pcur[i]; delete Pold[i]; delete Pnew[i];
    for (size_t k=0;k<Fk[i].size();k++) delete Fk[i][k];
    for (size_t k=0;k<Ck[i].size();k++) delete Ck[i][k];
    for (size_t k=0;k<Pk[i].size();k++) delete Pk[i][k];
  }
  for (size_t k=0;k<Xk.size();k++) delete Xk[k];
  for (size_t k=0;k<Hk.size();k++) delete Hk[k];
  // auxis is owned once by System::auxis_unique.
}

void Species::CopyParameters(Species* other)
{
  strcpy(basisname,other->basisname);
  strcpy(ppname,other->ppname);
  strcpy(guess,other->guess);
  type = other->type;
  sys = other->sys;
  mol = other->mol;

  // Do not alias basis/pps owned by the GUI species.  PrepareForSCF()
  // rebuilds the calculation basis from basisname. Sharing these pointers
  // caused use-after-free on a second calculation or after loading a file.

  nspin = other->nspin;
  restricted_spin = other->restricted_spin;
  hydrogen_hartree_block=other->hydrogen_hartree_block;
  hydrogen_slater_local=other->hydrogen_slater_local;
  hydrogen_center_id=other->hydrogen_center_id;
  hydrogen_atom_index=other->hydrogen_atom_index;
  hydrogen_atom_label=other->hydrogen_atom_label;
  for (int ispin=0;ispin<nspin;ispin++)
    npart[ispin] = other->npart[ispin];
  for (int ispin=0;ispin<nspin;ispin++)
    frac[ispin] = other->frac[ispin];
}

int Species::ActiveSpinBlocks(void) const
{
  if (hydrogen_hartree_block) return 1;
  return restricted_spin ? 1 : nspin;
}

bool Species::SinglePositron(void) const
{
  if (type!=POSITRON) return false;
  double n=0.0; int blocks=0;
  for (int s=0;s<nspin;s++) { n+=ParticleTarget(s); if (ParticleTarget(s)>0.0) blocks++; }
  return blocks==1 && n<=1.0;
}

double Species::SpinWeight(int spin) const
{
  if (hydrogen_hartree_block) return spin==ALPHA ? 1.0 : 0.0;
  if (!restricted_spin) return 1.0;
  return spin==ALPHA ? 2.0 : 0.0;
}

void Species::SetROKS(bool on)
{
  roks=on;
  if (!on) for (int k=0;k<2;k++) { delete Ftrue[k]; Ftrue[k]=0; }
}

// K = [Kc Kb Kc; Kb Kc Ka; Kc Ka Kc] en la base de orbitales actuales (Gregorio 2012, eq. 40-41; Roothaan),
// bloques en el orden cerrado, abierto, virtual; Kc=(Ka+Kb)/2. K_ao = S C K C^T S.
// mermin: K_pq=(da Ka+db Kb)/(da+db), ds=o_sp-o_sq con signo (condicion de rotar
// p,q); si da y db casi se cancelan, promedio. A ocupacion entera: c/o/v
bool Species::BuildROKSFock(double shift)
{
  if (!roks || nspin<2 || !F[ALPHA] || !F[BETA] || !C[ALPHA] || !S) return false;
  const int n=basis->nco;
  if (npart[ALPHA]<npart[BETA]) return false;
  for (int k=0;k<2;k++) { if (!Ftrue[k]) Ftrue[k]=new Matrix(n,n); Ftrue[k]->Copy(F[k]); }
  const size_t nn=size_t(n)*n;
  std::vector<double> c(nn),sc(nn),a(nn),b(nn),tmp(nn),ka(nn),kb(nn),k(nn);
  for (int i=0;i<n;i++) for (int m=0;m<n;m++) c[size_t(m)*n+i]=(*C[ALPHA])(m,i);   // c[m*n+i]: AO m, MO i
  auto mul=[&](const std::vector<double>&x,const std::vector<double>&y,std::vector<double>&z,bool xt,bool yt){   // z = op(x) op(y)
    std::fill(z.begin(),z.end(),0.0);
    for (int i=0;i<n;i++) for (int l=0;l<n;l++) {
      const double xv=xt?x[size_t(l)*n+i]:x[size_t(i)*n+l]; if (xv==0.0) continue;
      for (int j=0;j<n;j++) z[size_t(i)*n+j]+=xv*(yt?y[size_t(j)*n+l]:y[size_t(l)*n+j]); } };
  std::vector<double> fa(nn),fb(nn),sm(nn);
  for (int i=0;i<n;i++) for (int j=0;j<n;j++) { fa[size_t(i)*n+j]=(*F[ALPHA])(i,j); fb[size_t(i)*n+j]=(*F[BETA])(i,j); sm[size_t(i)*n+j]=(*S)(i,j); }
  mul(fa,c,tmp,false,false); mul(c,tmp,ka,true,false);   // C^T Fa C
  mul(fb,c,tmp,false,false); mul(c,tmp,kb,true,false);
  for (int i=0;i<n;i++) for (int j=0;j<n;j++) {
    const size_t ij=size_t(i)*n+j;
    const double da=oo[ALPHA][i]-oo[ALPHA][j],db=oo[BETA][i]-oo[BETA][j],size=std::fabs(da)+std::fabs(db);
    k[ij]=(size>1.0e-8 && std::fabs(da+db)>0.1*size) ? (da*ka[ij]+db*kb[ij])/(da+db) : 0.5*(ka[ij]+kb[ij]); }
  // desplazamiento de nivel: separa cerrado/abierto sin mover la solucion
  roks_shift=npart[ALPHA]>npart[BETA] ? shift : 0.0;
  for (int i=0;i<n;i++) k[size_t(i)*n+i]+=roks_shift*(2.0-oo[ALPHA][i]-oo[BETA][i]);
  mul(sm,c,sc,false,false);            // S C
  mul(sc,k,tmp,false,false);           // S C K
  mul(tmp,sc,a,false,true);            // S C K C^T S
  for (int i=0;i<n;i++) for (int j=0;j<n;j++) { const double v=0.5*(a[size_t(i)*n+j]+a[size_t(j)*n+i]); F[ALPHA]->SetValue(i,j,v); F[BETA]->SetValue(i,j,v); }
  return true;
}

Matrix* Species::EnsureTrueFock(int s)
{
  if (!Ftrue[s] && basis) Ftrue[s]=new Matrix(basis->nco,basis->nco);
  return Ftrue[s];
}

void Species::UnshiftROKS(void)
{
  if (!roks) return;
  for (int s=0;s<2;s++) for (int p=0;p<basis->nco;p++) moe[s][p]-=roks_shift*(2.0-oo[ALPHA][p]-oo[BETA][p]);
}

void Species::RestoreSpinFock(void)
{
  if (!roks) return;
  for (int k=0;k<2;k++) if (Ftrue[k] && F[k]) F[k]->Copy(Ftrue[k]);
}

bool Species::IsRestrictedSpin(void) const
{
  return restricted_spin;
}

bool Species::ExcitedDensity(int n,bool difference,Matrix& d) const
{
  const ExcitedStates &e=excited;
  if (n<0 || n>=e.Count()) return false;
  const int no=e.no,nv=e.nv,nmo=no+nv,nbas=e.nbas;
  const vector<double> &x=e.x[n],&y=e.y[n];
  vector<double> m(size_t(nmo)*nmo,0.0);   // en la base de orbitales
  if (!difference)
    for (int i=0;i<no;i++)
      for (int a=0;a<nv;a++)
        m[size_t(i)*nmo+no+a]=m[size_t(no+a)*nmo+i]=sqrt(0.5)*(x[i*nv+a]+y[i*nv+a]);
  else
  {
    for (int a=0;a<nv;a++)
      for (int b=0;b<nv;b++)
        for (int i=0;i<no;i++) m[size_t(no+a)*nmo+no+b]+=x[i*nv+a]*x[i*nv+b]+y[i*nv+a]*y[i*nv+b];
    for (int i=0;i<no;i++)
      for (int j=0;j<no;j++)
        for (int a=0;a<nv;a++) m[size_t(i)*nmo+j]-=x[i*nv+a]*x[j*nv+a]+y[i*nv+a]*y[j*nv+a];
  }
  vector<double> half(size_t(nbas)*nmo,0.0);
  for (int mu=0;mu<nbas;mu++)
    for (int p=0;p<nmo;p++)
      for (int q=0;q<nmo;q++) half[size_t(mu)*nmo+q]+=e.c[size_t(mu)*nmo+p]*m[size_t(p)*nmo+q];
  for (int mu=0;mu<nbas;mu++)
    for (int nu=0;nu<nbas;nu++)
    {
      double v=0.0;
      for (int q=0;q<nmo;q++) v+=half[size_t(mu)*nmo+q]*e.c[size_t(nu)*nmo+q];
      d(mu,nu)=v;
    }
  return true;
}

void Species::SetRestrictedSpin(bool value)
{
  if (hydrogen_hartree_block) { restricted_spin=false; return; }
  restricted_spin=value && nspin>1 && ParticleTarget(ALPHA)==ParticleTarget(BETA);
  if (restricted_spin) SynchronizeRestrictedSpin();
}

void Species::ConfigureHydrogenHartreeBlock(int center_id,int atom_index,
                                            const std::string& label)
{
  hydrogen_hartree_block=true;
  hydrogen_slater_local=false;
  hydrogen_center_id=center_id;
  hydrogen_atom_index=atom_index;
  hydrogen_atom_label=label;
  restricted_spin=false;
  npart[ALPHA]=1;
  npart[BETA]=0;
  // ocupacion fraccionaria de prueba del primer H: AGAVE_HYDROGEN_OCC=q, 0<=q<=1
  const char *q=getenv("AGAVE_HYDROGEN_OCC");
  if (q && center_id==0)
  {
    cout << "WARNING: AGAVE_HYDROGEN_OCC=" << q << " on quantum H atom " << atom_index+1 << " (test only)" << endl;
    ChangeNumber(atof(q),ALPHA);
  }
}

void Species::ConfigureHydrogenSlaterLocal(void)
{
  hydrogen_hartree_block=false;
  hydrogen_slater_local=true;
  hydrogen_center_id=-1;
  hydrogen_atom_index=-1;
  hydrogen_atom_label.clear();
}

void Species::SynchronizeRestrictedSpin(void)
{
  if (!restricted_spin || nspin<2) return;
  nmo[BETA]=nmo[ALPHA];
  density_change[BETA]=density_change[ALPHA];
  density_change_max[BETA]=density_change_max[ALPHA];
  for (int i=0;i<MAXSTO;i++)
  {
    oo[BETA][i]=oo[ALPHA][i];
    moe[BETA][i]=moe[ALPHA][i];
  }
  if (F[ALPHA] && F[BETA]) F[BETA]->Copy(F[ALPHA]);
  if (C[ALPHA] && C[BETA]) C[BETA]->Copy(C[ALPHA]);
  if (P[ALPHA] && P[BETA]) P[BETA]->Copy(P[ALPHA]);
  if (Kexact[ALPHA] && Kexact[BETA]) Kexact[BETA]->Copy(Kexact[ALPHA]);
  if (F1[ALPHA] && F1[BETA]) F1[BETA]->Copy(F1[ALPHA]);
  if (P1[ALPHA] && P1[BETA]) P1[BETA]->Copy(P1[ALPHA]);
  if (x[ALPHA] && x[BETA]) x[BETA]->Copy(x[ALPHA]);
  if (z[ALPHA] && z[BETA]) z[BETA]->Copy(z[ALPHA]);
  if (x1[ALPHA] && x1[BETA]) x1[BETA]->Copy(x1[ALPHA]);
  if (z1[ALPHA] && z1[BETA]) z1[BETA]->Copy(z1[ALPHA]);
}

void Species::WriteFile(const char* filename,int id)
{
  ofstream f(filename,ios::app);
  f << endl << " Species ID: "<<id<<endl;
  for (int i=0;i<nspin;i++)
    f << " Number of particles of spin "<<id<<" is "<<npart[i]<<endl;
  f.close();

  basis->WriteFile(filename);
};

void Species::ReadFile(const char*filename,const char*fmt, int q)
{
  cout << "Basis for species "<<q<<endl;
  if (basis)
  {
    delete basis;
    basis = new Basis(mol);
  }
  basis->ReadFile(filename,fmt,q);

  if ( strcasecmp( fmt , "AGV" ) == 0 )
  {
    ReadAGV(filename,q);
  }
  else if ( strcasecmp( fmt , "D2K" ) == 0 )
  {
    ReadD2K(filename,q);
  }

};

// unico lugar con el signo de coulomb entre especies (scf y adpt)
double Species::CoulombFactor(Species *other)
{
  return (other==this && hydrogen_hartree_block) ? 0.0 : Charge()*other->Charge();
}

double Species::Charge()
{
  double charge = -1.0;

  if (type==ELECTRON)
  {
    charge = -1.0;
  }
  else if ((type==HYDROGEN)||
	   (type==POSITRON)||
	   (type==PROTON))
  {
    charge = 1.0;
  }

  return charge;
}

double Species::Mass()
{
  double mass = 1.0;

  if ((type==ELECTRON)||(type==POSITRON))
  {
    mass = 1.0;
  }
  else if ((type==HYDROGEN)||(type==PROTON))
  {
    mass = 1836.2;
  }

  return mass;
}

void Species::ChangeGuess(const char* newguess)
{
  strcpy(guess,newguess);
}


bool Species::PrepareForSCF(bool print)
{
  if (print)
  {
    cout << "Preparing for SCF species "<<endl;
    cout << TotalNumberOfParticles() << " of type "<<type<<endl;
  }

  if (print)
  {
    if (type==ELECTRON) cout << " ELECTRON "<<endl;
    else if (type==POSITRON) cout << " POSITRON "<<endl;
    else if (type==HYDROGEN) cout << " HYDROGEN "<<endl;
    else if (type==PROTON) cout << " PROTON "<<endl;
  }

  Time one_body_timer;
  time_spherical_transform_one_body=0.0;
  if (basis) delete basis;
  basis = new Basis(mol);
  if (type==HYDROGEN && sys->HydrogenModelActive())
  {
    vector<int> owners;
    if (hydrogen_hartree_block) owners.push_back(hydrogen_atom_index);
    else owners=sys->QuantumHydrogenOwners();
    if (!basis->ReadNuclearBasis(basisname,owners,sys->preparation_error))
    {
      cerr << "HYDROGEN BASIS ERROR: " << sys->preparation_error << endl;
      return false;
    }
  }
  else if (type==PROTON && strcmp(basisname,"PROTON-DZVP")==0)
  {
    if (!basis->ReadProtonDZVP(AgaveBasisLibraryPath(),sys->preparation_error))
    {
      cerr << "PROTON BASIS ERROR: " << sys->preparation_error << endl;
      return false;
    }
  }
  else if (sys->QuantumHydrogensAll() && (type==PROTON || type==HYDROGEN))
  {
    if (!basis->ReadProtonTemplate(AgaveBasisLibraryPath(),basisname,
                                   sys->FixedProtonOnH(),sys->preparation_error))
    {
      cerr << "PROTON BASIS ERROR: " << sys->preparation_error << endl;
      return false;
    }
  }
  else basis->ReadLibrary(AgaveBasisLibraryPath(),basisname,type);
  if (type==ELECTRON)
    for (size_t is=0;is<basis->set.size();is++)
      if (basis->set[is]->nco<1)
      {
        cout << "ERROR: basis " << basisname << " not found for element " << basis->set[is]->elname << " (atom " << is+1 << ")" << endl;
        return false;
      }
  if (print) basis->PrintOut();
  int dbas = basis->nco;
  schwarz_bounds.clear();
  schwarz_nshell=0;
  if (print)
    cout << "Number of BASIS functions "<<dbas<<endl;

  if (dbas<1)
  {
    cout << "ERROR: basis " << basisname << " contains no functions for species " << type << endl;
    return false;
  }

  delete S; S = new Matrix(dbas,dbas);
  OneParticleMatrix(basis,S,noshift,"overlap");

  delete X; X = new Matrix(dbas,dbas);
  X->Copy(S);
  std::vector<double> overlap_values(dbas);
  X->SVDPower(&overlap_values[0],-0.5,1.0e-8);
  nullity=(int)std::count(overlap_values.begin(),overlap_values.end(),0.0);
  if (print && nullity) cout << "Linearly dependent combinations removed: " << nullity << endl;
  if (nullity>=dbas)
  {
    cout << "ERROR: basis " << basisname << " has no linearly independent functions" << endl;
    return false;
  }

  delete T; T = new Matrix(dbas,dbas);
  OneParticleMatrix(basis,T,noshift,"kinetic");

  delete V; V = new Matrix(dbas,dbas);
  OneParticleMatrix(basis,V,noshift,"core");

  delete H; H = new Matrix(dbas,dbas);
  H->Copy(T);
  H->Add(V);
  time_one_body_build=one_body_timer.Seconds();

  //SALCs
  /*
  cout << endl;
  cout << " === PRIMARY BASIS ==="<<endl;
  cout << endl;
  if (U) delete U;
  U = new Matrix(dbas,dbas);
  U->Copy(H);
  sys->symmetry->BuildSALCs(basis,U,X);
  */


  int i;

  dbas = basis->nco;
  for (int ispin=0;ispin<nspin;ispin++)
  {
    nmo[ispin] = dbas;
    if (F[ispin]) delete F[ispin];
    if (C[ispin]) delete C[ispin];
    if (P[ispin]) delete P[ispin];
    F[ispin] = new Matrix(dbas,dbas);
    C[ispin] = new Matrix(dbas,dbas);
    P[ispin] = new Matrix(dbas,dbas);

    if (npart[ispin]<0 || npart[ispin]>dbas || npart[ispin]>MAXSTO)
    {
      cout << "ERROR: invalid number of particles for species " << type
           << " spin " << ispin << ": " << npart[ispin]
           << " (basis dimension " << dbas << ")" << endl;
      return false;
    }
    for (i=0;i<npart[ispin];i++) oo[ispin][i] = 1.0;
    for (i=npart[ispin];i<dbas;i++) oo[ispin][i] = 0.0;
    if (frac[ispin]>0.0)
    {
      if (IsRestrictedSpin() || IsROKS() || npart[ispin]>=dbas)
      {
        cout << "ERROR: fractional occupation needs REFERENCE U and a free orbital" << endl;
        return false;
      }
      oo[ispin][npart[ispin]] = frac[ispin];
    }
    P[ispin]->SetZero();
    F[ispin]->SetZero();
    C[ispin]->SetZero();
  }
  PrepareMeanFieldStorage();
  return true;
};

void Species::PrepareMeanFieldStorage()
{
  for (size_t i=0;i<Jfrom.size();i++) delete Jfrom[i];
  Jfrom.clear();
  time_coulomb_from.assign(sys->species.size(),0.0);
  coulomb_quartets_from.assign(sys->species.size(),0);
  int dbas=basis ? basis->nco : 0;
  if (dbas<1) return;
  for (size_t i=0;i<sys->species.size();i++) Jfrom.push_back(new Matrix(dbas,dbas));
  for (int ispin=0;ispin<nspin;ispin++)
  {
    delete Kexact[ispin];
    Kexact[ispin]=new Matrix(dbas,dbas);
  }
}

void Species::PrepareForFitting(bool print)
{

  int dabas;
  dabas = auxis->nco;

  if (dabas<=0) return;

  for (int i=0;i<nspin;i++)
  {
    if (x[i]) delete x[i];
    if (z[i]) delete z[i];
    x[i] = new Array(dabas);
    z[i] = new Array(dabas);
  }

  if (print)
    cout << " === AUXILIARY BASIS ==="<<endl;

  if (Uaux) delete Uaux;
  Uaux = new Matrix(dabas,dabas);
  OneParticleMatrix(auxis,Uaux,noshift,"kinetic");
  OneParticleMatrix(auxis,Uaux,noshift,"core");
  Matrix Xaux(dabas,dabas);
  OrthogonalizationMatrix(auxis,&Xaux);
  //rfm sys->symmetry->BuildSALCs(auxis,Uaux,&Xaux);
};

void Species::PrepareForLinearResponse()
{
  int dabas,dbas;

  dabas = auxis->nco;
  dbas = basis->nco;

  for (int i=0;i<nspin;i++)
  {
    if (F1[i]) delete F1[i];
    if (P1[i]) delete P1[i];
    F1[i] = new Matrix(dbas,dbas);
    P1[i] = new Matrix(dbas,dbas);

    if (x1[i]) delete x1[i];
    if (z1[i]) delete z1[i];
    x1[i] = new Array(dabas);
    z1[i] = new Array(dabas);
  }
};

bool Species::PrepareForRT()
{
  bool res;
  int dbas;

  dbas = basis->nco;

  res = true;
  for (int i=0;i<nspin;i++)
  {
    if (Fcur[i]) delete Fcur[i];
    if (Fold[i]) delete Fold[i];
    if (Fnew[i]) delete Fnew[i];
    if (Fmid[i]) delete Fmid[i];
    Fcur[i] = new Matrix(dbas,dbas);
    Fold[i] = new Matrix(dbas,dbas);
    Fnew[i] = new Matrix(dbas,dbas);
    Fmid[i] = new Matrix(dbas,dbas);

    if (Pcur[i]) delete Pcur[i];
    if (Pold[i]) delete Pold[i];
    if (Pnew[i]) delete Pnew[i];
    Pcur[i] = new ComplexMatrix(dbas,dbas);
    Pold[i] = new ComplexMatrix(dbas,dbas);
    Pnew[i] = new ComplexMatrix(dbas,dbas);

    if (F[i])
    {
      // Change F to orthogonal basis
      //rfm TransformMatrixBasis(F[i],true,false);

      // Take SCF matrix
      Fcur[i]->Copy(F[i]);
      Fold[i]->Copy(F[i]);

      // Change F to non-orthogonal basis
      //rfm TransformMatrixBasis(F[i],false,false);
    }
    else
    {
      cout << "Preparing RT but reference Fock matrix not available"<<endl;
      res = false;
    }

    if (P[i])
    {
      // Change P to orthogonal basis
      //rfm TransformMatrixBasis(P[i],true,true);

      // Take SCF density matrix
      Pcur[i]->SetZero();
      Pcur[i]->CopyRealMatrix(P[i],true,true);

      // Change P to non-orthogonal basis
      //rfm TransformMatrixBasis(P[i],false,true);
    }
    else
    {
      cout << "Preparing RT but reference density matrix is not available"<<endl;
      res = false;
    }

    if (!res) break;
  }

  return res;
};

void Species::OrthogonalizationMatrix(Basis* basis,Matrix* X)
{
  // Build overlap matrix
  X->SetZero();
  OneParticleMatrix(basis,X,noshift,"overlap");
  //verb X->PrintOut("OVERLAP",15,5);

  // Allocate auxiliary fields
  double *values;
  values = new double[basis->nco];
  X->SVDPower(values,-0.5,1.0e-8);
  delete[] values;
}


void Species::OneParticleMatrix(Basis* basis,Matrix *mat, double* shift, const char* option)
{
  int dao,i,iset,ishl,j,jset,jshl,k,lla,llb,lmax;
  double ra[3],rb[3],rc[3];
  double **intblk, **intblk2;
  Shell *sa,*sb;
  const bool time_spherical_one_body=
    type==HYDROGEN && basis && basis->spherical_primary &&
    (strncmp(option,"overlap",7)==0 || strncmp(option,"kinet",5)==0 ||
     strncmp(option,"core",4)==0);

  lmax = basis->LMax();
  dao = ((lmax+1)*(lmax+2))/2;

  intblk = new double*[dao];
  for (i=0;i<dao;i++)
    intblk[i] = new double[dao];
  if ( strncmp(option,"core",4) == 0 )
  {
    intblk2 = new double*[dao];
    for (i=0;i<dao;i++)
      intblk2[i] = new double[dao];
  };

  for (iset=0;iset<(signed)basis->set.size();iset++)
  {
    basis->mol->atom[iset]->Double(ra);
    for (jset=0;jset<(signed)basis->set.size();jset++)
    {
      rb[0] = basis->mol->atom[jset]->x + shift[0];
      rb[1] = basis->mol->atom[jset]->y + shift[1];
      rb[2] = basis->mol->atom[jset]->z + shift[2];
      for (ishl=0;ishl<(signed)basis->set[iset]->shell.size();ishl++)
      {
        sa = basis->set[iset]->shell[ishl];
        lla = basis->set[iset]->ll + sa->ll;
        for (jshl=0;jshl<(signed)basis->set[jset]->shell.size();jshl++)
        {
          sb = basis->set[jset]->shell[jshl];
          llb = basis->set[jset]->ll + sb->ll;
          if ((jset>iset)||((jset==iset)&&(jshl>=ishl)))
          {
            if ( strncmp(option,"kinet",5) == 0 )
            {
              sys->gaussi->Kinetic(ra,rb,sa,sb,intblk,0,true);
              // Apply mass
              for (i=0;i<sa->nco;i++)
                for (j=0;j<sb->nco;j++)
                  intblk[i][j] /= Mass();
            }
            else if ( strncmp(option,"esp",3) == 0 )
            {
	      k = atoi(&option[3]);
              rc[0] = sys->mol->atom[k]->x;
              rc[1] = sys->mol->atom[k]->y;
              rc[2] = sys->mol->atom[k]->z;
              sys->gaussi->Core(ra,rb,rc,sa,sb,intblk,0,0,true);
              for (i=0;i<sa->nco;i++)
                for (j=0;j<sb->nco;j++)
                  intblk[i][j] *= Charge();
            }
            else if ( strncmp(option,"core",4) == 0 )
            {
              for (i=0;i<sa->nco;i++)
                for (j=0;j<sb->nco;j++)
                  intblk[i][j] = 0.0;
              // Coulomb potential due to point charges
              for (k=0;k<sys->mol->Natom();k++)
              {
                if (sys->mol->atom[k]->zeff>0.0)
                {
                  rc[0] = sys->mol->atom[k]->x;
                  rc[1] = sys->mol->atom[k]->y;
                  rc[2] = sys->mol->atom[k]->z;
                  sys->gaussi->Core(ra,rb,rc,sa,sb,intblk2,0,0,true);
                  for (i=0;i<sa->nco;i++)
                    for (j=0;j<sb->nco;j++)
                      intblk[i][j] += intblk2[i][j]*
                      sys->mol->atom[k]->zeff*Charge();
                }
              }
            }
            else if ( strncmp(option,"dipole",6) == 0 )
            {
              if ( strncmp(option,"dipole x",8) == 0 )
                sys->gaussi->Dipole(ra,rb,sa,sb,intblk,0);
              else if ( strncmp(option,"dipole y",8) == 0 )
                sys->gaussi->Dipole(ra,rb,sa,sb,intblk,1);
              else sys->gaussi->Dipole(ra,rb,sa,sb,intblk,2);
            }
            else if ( strncmp(option,"second moment",13) == 0 )
            {
              if ( strncmp(option,"second moment x",15) == 0 )
                sys->gaussi->SecondMoment(ra,rb,sa,sb,intblk,0);
              else if ( strncmp(option,"second moment y",15) == 0 )
                sys->gaussi->SecondMoment(ra,rb,sa,sb,intblk,1);
              else sys->gaussi->SecondMoment(ra,rb,sa,sb,intblk,2);
            }
            else
            {
              sys->gaussi->Overlap(ra,rb,sa,sb,intblk,0,true);
            }
            const PhysicalClock::time_point transform_start=PhysicalClock::now();
            for (i=0;i<sa->AOCount();i++)
              for (j=0;j<sb->AOCount();j++)
                mat->ShiftValue(lla+i,llb+j,
                                TransformedOneBody(intblk,sa,sb,i,j));
            if (time_spherical_one_body)
              time_spherical_transform_one_body+=ElapsedSeconds(transform_start);
          }
        }
      }
    }
  }

  for (i=0;i<dao;i++)
    delete[] intblk[i];
  delete[] intblk;
  if ( strncmp(option,"core",4) == 0 )
  {
    for (i=0;i<dao;i++)
      delete[] intblk2[i];
    delete[] intblk2;
  }

  mat->Symmetrize();
}


void Species::FockFromCore()
{
  for (int ispin=0;ispin<ActiveSpinBlocks();ispin++)
    F[ispin]->Copy(H);
  // campo estatico de prueba (campo finito): AGAVE_STATIC_FIELD="fx fy fz" en u.a.
  if (const char *sf=getenv("AGAVE_STATIC_FIELD"))
  {
    double ef[3]={0.0,0.0,0.0};
    if (sscanf(sf,"%lf %lf %lf",&ef[0],&ef[1],&ef[2])==3)
    {
      if (!D[0]) EvaluateDipoleMatrices();
      AddElectricFieldToFock(ef);
    }
  }
  SynchronizeRestrictedSpin();
}

double Species::Energy()
{
  double energy=0.0;
  for (int ispin=0;ispin<ActiveSpinBlocks();ispin++)
  {
    const double w=SpinWeight(ispin);
    energy += 0.5*w*P[ispin]->QTrace(F[ispin]);
    energy += 0.5*w*P[ispin]->QTrace(H);
  }

  // ADFT double-counting correction. Exact HF has no auxiliary objects.
  if (auxis && sys->G)
  {
    int dabas=auxis->nco;
    Array y(dabas);
    for (int ispin=0;ispin<ActiveSpinBlocks();ispin++)
      if (x[ispin] && z[ispin])
      {
        x[ispin]->Transform(sys->G,&y);
        energy -= 0.5*SpinWeight(ispin)*y.SumProduct(z[ispin]);
      }
  }
  return energy;
}

double Species::ParticleNumber(int ispin)
{
  if (!S || ispin<0 || ispin>=nspin || !P[ispin]) return 0.0;
  return P[ispin]->QTrace(S);
}

double Species::ChargeIntegral()
{
  double np=0.0;
  for (int ispin=0;ispin<ActiveSpinBlocks();ispin++)
    np += SpinWeight(ispin)*ParticleNumber(ispin);
  return np;
}

double Species::KineticEnergy()
{
  double value=0.0;
  if (!T) return value;
  for (int ispin=0;ispin<ActiveSpinBlocks();ispin++)
    value += SpinWeight(ispin)*P[ispin]->QTrace(T);
  return value;
}

double Species::ExternalPotentialEnergy()
{
  double value=0.0;
  if (!V) return value;
  for (int ispin=0;ispin<ActiveSpinBlocks();ispin++)
    value += SpinWeight(ispin)*P[ispin]->QTrace(V);
  return value;
}

double Species::InteractionTrace(size_t jspec)
{
  if (jspec>=Jfrom.size() || !Jfrom[jspec]) return 0.0;
  Matrix ptot(basis->nco,basis->nco);
  GetDensityMatrix(&ptot);
  return ptot.QTrace(Jfrom[jspec]);
}

double Species::SelfCoulombEnergy()
{
  for (size_t i=0;i<sys->species.size();i++)
    if (sys->species[i]==this) return 0.5*InteractionTrace(i);
  return 0.0;
}

double Species::ExactExchangeEnergy()
{
  double value=0.0;
  for (int ispin=0;ispin<ActiveSpinBlocks();ispin++)
    if (Kexact[ispin])
      value += 0.5*SpinWeight(ispin)*P[ispin]->QTrace(Kexact[ispin]);
  return value;
}

double Species::CrossOverlapMetric(Species *other)
{
  if (!other || !basis || !other->basis) return 0.0;
  vector<ShellRef> left=FlattenShells(basis),right=FlattenShells(other->basis);
  double sum2=0.0; long long count=0;
  const int dao=((std::max(basis->LMax(),other->basis->LMax())+1)*
                 (std::max(basis->LMax(),other->basis->LMax())+2))/2;
  vector< vector<double> > storage(dao,vector<double>(dao,0.0));
  vector<double*> block(dao,(double*)0);
  for (int i=0;i<dao;i++) block[i]=&storage[i][0];
  for (size_t a=0;a<left.size();a++) for (size_t b=0;b<right.size();b++)
  {
    sys->gaussi->Overlap(left[a].r,right[b].r,left[a].shell,right[b].shell,&block[0],0,true);
    for (int i=0;i<left[a].shell->AOCount();i++)
      for (int j=0;j<right[b].shell->AOCount();j++)
      {
        const double value=TransformedOneBody(&block[0],left[a].shell,right[b].shell,i,j);
        sum2+=value*value; count++;
      }
  }
  return count ? std::sqrt(sum2/double(count)) : 0.0;
}

double Species::HartreePairExchangeDiagnostic(Species *other)
{
  if (!hydrogen_hartree_block || !other || !other->hydrogen_hartree_block ||
      !C[ALPHA] || !other->C[ALPHA]) return 0.0;
  vector<ShellRef> own=FlattenShells(basis),oth=FlattenShells(other->basis);
  Integrator integrator;
  integrator.SetInteraction(&GammaCoulomb);
  IntegralBlock block;
  double value=0.0;
  for (size_t a=0;a<own.size();a++) for (size_t b=0;b<oth.size();b++)
    for (size_t c=0;c<oth.size();c++) for (size_t d=0;d<own.size();d++)
    {
      bool skip[2];
      integrator.Interaction(own[a].r,oth[b].r,oth[c].r,own[d].r,
        own[a].shell,oth[b].shell,oth[c].shell,own[d].shell,
        block.v,TOLNUM,skip,0,0,0);
      for (int ia=0;ia<own[a].shell->AOCount();ia++)
        for (int jb=0;jb<oth[b].shell->AOCount();jb++)
          for (int kc=0;kc<oth[c].shell->AOCount();kc++)
            for (int ld=0;ld<own[d].shell->AOCount();ld++)
              value+=(*C[ALPHA])(own[a].ll+ia,0)*(*other->C[ALPHA])(oth[b].ll+jb,0)*
                     (*other->C[ALPHA])(oth[c].ll+kc,0)*(*C[ALPHA])(own[d].ll+ld,0)*
                     TransformedERI(block,own[a],oth[b],oth[c],own[d],ia,jb,kc,ld);
    }
  return value;
}

void Species::PositionExpectation(double *mean)
{
  if (!mean) return;
  mean[0]=mean[1]=mean[2]=0.0;
  if (!basis || basis->nco<1) return;
  Matrix density(basis->nco,basis->nco);
  GetDensityMatrix(&density);
  const double particles=ChargeIntegral();
  if (particles==0.0) return;
  const char *options[]={"dipole x","dipole y","dipole z"};
  for (int axis=0;axis<3;axis++)
  {
    Matrix moment(basis->nco,basis->nco);
    OneParticleMatrix(basis,&moment,noshift,options[axis]);
    mean[axis]=density.QTrace(&moment)/particles;
  }
}

double Species::PositionVariance(double *mean)
{
  if (!mean || !basis || basis->nco<1) return 0.0;
  PositionExpectation(mean);
  Matrix density(basis->nco,basis->nco);
  GetDensityMatrix(&density);
  const double particles=ChargeIntegral();
  if (particles==0.0) return 0.0;
  const char *options[]={"second moment x","second moment y","second moment z"};
  double variance=0.0;
  for (int axis=0;axis<3;axis++)
  {
    Matrix moment2(basis->nco,basis->nco);
    OneParticleMatrix(basis,&moment2,noshift,options[axis]);
    const double second=density.QTrace(&moment2)/particles;
    variance+=second-mean[axis]*mean[axis];
  }
  return variance;
}

double Species::OrthonormalityError(int ispin)
{
  if (!S || !C[ispin]) return 1.0e100;
  int n=basis->nco;
  Matrix sc(n,n),ct(n,n),o(n,n);
  S->Multiply(C[ispin],&sc,true);
  ct.Copy(C[ispin]); ct.Transpose();
  ct.Multiply(&sc,&o,true);
  double err=0.0;
  for (int i=0;i<n;i++)
    for (int j=0;j<n;j++)
      err=std::max(err,std::fabs(o(i,j)-(i==j && i<n-nullity ? 1.0 : 0.0)));
  return err;
}

// smear de deMon (smrden.f): reparte en una ventana centrada en el HOMO
void Species::SmearOccupations(int spin,double width)
{
  const int n=nmo[spin],ne=npart[spin];
  if (ne<1 || ne>n) return;
  std::vector<int> id(n);
  for (int i=0;i<n;i++) id[i]=i;
  std::stable_sort(id.begin(),id.end(),[&](int a,int b){ return moe[spin][a]<moe[spin][b]; });
  const double homo=moe[spin][id[ne-1]],low=homo-0.5*width,top=homo+0.5*width;
  int first=0,last=ne-1;
  while (first<ne-1 && moe[spin][id[first]]<low) first++;
  while (last+1<n && moe[spin][id[last+1]]<=top) last++;
  double electrons=ne-first,distance=0.0;
  for (int k=first;k<=last;k++) distance+=top-moe[spin][id[k]];
  for (int k=0;k<n;k++) oo[spin][id[k]]=k<first ? 1.0 : 0.0;
  for (int k=first;k<=last;k++)
  {
    const double d=top-moe[spin][id[k]];
    const double f=std::min(1.0,electrons*d/distance);
    oo[spin][id[k]]=f;
    electrons-=f; distance-=d;
  }
}

void Species::IntegerOccupations()
{
  smeared=false;
  for (int s=0;s<nspin;s++)
  {
    for (int i=0;i<basis->nco;i++) oo[s][i]=i<npart[s] ? 1.0 : 0.0;
    if (frac[s]>0.0 && npart[s]<basis->nco) oo[s][npart[s]]=frac[s];
  }
}

void Species::DetectSmeared()
{
  smeared=false;
  for (int s=0;s<nspin;s++)
    for (int p=0;p<nmo[s];p++)
      if (frac[s]<=0.0 && oo[s][p]>1.0e-6 && oo[s][p]<1.0-1.0e-6) smeared=true;
}

double Species::IdempotencyError(int ispin)
{
  if (frac[ispin]>0.0 || smeared) return -1.0; // fraccionaria: no se evalua
  if (!S || !P[ispin]) return 1.0e100;
  int n=basis->nco;
  Matrix ps(n,n),psp(n,n);
  P[ispin]->Multiply(S,&ps,true);
  ps.Multiply(P[ispin],&psp,true);
  double err=0.0;
  for (int i=0;i<n;i++)
    for (int j=0;j<n;j++)
      err=std::max(err,std::fabs(psp(i,j)-(*P[ispin])(i,j)));
  return err;
}

double Species::CommutatorError(int ispin)
{
  if (!S || !P[ispin] || !F[ispin]) return 1.0e100;
  int n=basis->nco;
  Matrix fp(n,n),fps(n,n),sp(n,n),spf(n,n);
  F[ispin]->Multiply(P[ispin],&fp,true);
  fp.Multiply(S,&fps,true);
  S->Multiply(P[ispin],&sp,true);
  sp.Multiply(F[ispin],&spf,true);
  double err=0.0;
  for (int i=0;i<n;i++)
    for (int j=0;j<n;j++)
      err=std::max(err,std::fabs(fps(i,j)-spf(i,j)));
  return err;
}

double Species::CommutatorRMSError(int ispin)
{
  if (!S || !P[ispin] || !F[ispin] || !basis || basis->nco<1) return 1.0e100;
  const int n=basis->nco;
  Matrix fp(n,n),fps(n,n),sp(n,n),spf(n,n);
  F[ispin]->Multiply(P[ispin],&fp,true);
  fp.Multiply(S,&fps,true);
  S->Multiply(P[ispin],&sp,true);
  sp.Multiply(F[ispin],&spf,true);
  double sum2=0.0;
  for (int i=0;i<n;i++)
    for (int j=0;j<n;j++)
    {
      const double r=fps(i,j)-spf(i,j);
      sum2+=r*r;
    }
  return std::sqrt(sum2/double(n*n));
}

bool Species::MatricesFinite()
{
  if (!S || !T || !V || !H || !X) return false;
  if (!S->IsFinite() || !T->IsFinite() || !V->IsFinite() || !H->IsFinite() || !X->IsFinite()) return false;
  for (int ispin=0;ispin<nspin;ispin++)
    if (!P[ispin] || !F[ispin] || !C[ispin] ||
        !P[ispin]->IsFinite() || !F[ispin]->IsFinite() || !C[ispin]->IsFinite()) return false;
  return true;
}

void Species::Dipole(double *dipole)
{
  int dbas,i;
  size_t ispin;
  double charge;

  for (i=0;i<3;i++)
    dipole[i] = 0.0;

  charge = Charge();
  for (ispin=0;ispin<(size_t)ActiveSpinBlocks();ispin++)
    for (i=0;i<3;i++)
      dipole[i] += charge*SpinWeight(ispin)*P[ispin]->QTrace(D[i]);
}

void Species::EnsureSchwarzBounds()
{
  vector<ShellRef> refs=FlattenShells(basis);
  const int n=(int)refs.size();
  if (n==schwarz_nshell && (int)schwarz_bounds.size()==n*n) return;

  schwarz_nshell=n;
  schwarz_bounds.assign(n*n,0.0);
  integral_bound_evaluations=0;
  if (n==0) return;

  sys->gaussi->SetInteraction(&GammaCoulomb);
  IntegralBlock *block=new IntegralBlock;
  bool skip[2];
  for (int a=0;a<n;a++)
    for (int b=a;b<n;b++)
    {
      sys->gaussi->Interaction(refs[a].r,refs[b].r,refs[a].r,refs[b].r,
                               refs[a].shell,refs[b].shell,
                               refs[a].shell,refs[b].shell,
                               block->v,TOLNUM,skip,0,0,0);
      double diagonal_max=0.0;
      for (int i=0;i<refs[a].shell->nco;i++)
        for (int j=0;j<refs[b].shell->nco;j++)
          diagonal_max=std::max(diagonal_max,std::fabs(block->v[i][j][i][j]));
      const double bound=std::sqrt(std::max(0.0,diagonal_max));
      schwarz_bounds[a*n+b]=bound;
      schwarz_bounds[b*n+a]=bound;
      integral_bound_evaluations++;
    }
  delete block;
}

double Species::SchwarzBound(int a,int b) const
{
  if (a<0 || b<0 || a>=schwarz_nshell || b>=schwarz_nshell) return 0.0;
  return schwarz_bounds[a*schwarz_nshell+b];
}

void Species::TwoParticleMatrix(bool doex,double screening_tolerance,bool parallel)
{
  integral_quartets_evaluated=0;
  integral_quartets_screened=0;
  coulomb_quartets_evaluated=0;
  exchange_quartets_evaluated=0;
  time_coulomb_build=0.0;
  time_exchange_build=0.0;
  time_spherical_transform=0.0;
  time_coulomb_from.assign(sys->species.size(),0.0);
  coulomb_quartets_from.assign(sys->species.size(),0);

  if (Jfrom.size()!=sys->species.size()) PrepareMeanFieldStorage();
  for (size_t j=0;j<Jfrom.size();j++) Jfrom[j]->SetZero();
  for (int spin=0;spin<ActiveSpinBlocks();spin++) Kexact[spin]->SetZero();

  vector<ShellRef> own=FlattenShells(basis);
  const int na=(int)own.size();
  if (na==0) return;

  const bool screening=screening_tolerance>0.0;
  if (screening) EnsureSchwarzBounds();
  sys->gaussi->SetInteraction(&GammaCoulomb);

#ifdef AGAVE_OPENMP
  const bool use_parallel=parallel;
  const int nthreads=use_parallel ? omp_get_max_threads() : 1;
#else
  const bool use_parallel=false;
  const int nthreads=1;
  (void)parallel;
#endif

  // Integrators and large four-index work blocks are private to each thread.
  vector<Integrator*> integrators(nthreads,(Integrator*)0);
  vector<IntegralBlock*> blocks(nthreads,(IntegralBlock*)0);
  for (int t=0;t<nthreads;t++)
  {
    integrators[t]=(t==0 && nthreads==1) ? sys->gaussi : new Integrator();
    integrators[t]->SetInteraction(&GammaCoulomb);
    blocks[t]=new IntegralBlock;
  }

  for (size_t jspec=0;jspec<sys->species.size();jspec++)
  {
    Species *other=sys->species[jspec];
    // A Hartree product contains no self interaction.  Omit J_II and K_II
    // at the functional level instead of relying on numerical cancellation.
    if (other==this && (CoulombFactor(this)==0.0 || (doex && SinglePositron())))
      continue;
    vector<ShellRef> oth=FlattenShells(other->basis);
    const int no=(int)oth.size();
    if (screening) other->EnsureSchwarzBounds();

    Matrix density(other->basis->nco,other->basis->nco);
    other->GetDensityMatrix(&density);
    density.Scale(CoulombFactor(other));

    const bool combined_exchange=(doex && other==this && !hydrogen_hartree_block);
    long long evaluated=0,screened_count=0;
    double coulomb_seconds=0.0,exchange_seconds=0.0,spherical_seconds=0.0;

    if (!combined_exchange)
    {
      // Coulomb: (ab|cd) is symmetric in a<->b and c<->d.  Build only
      // upper shell pairs and account for the lower density block by a
      // factor of two. Each target shell pair is owned by one thread.
      const int ntarget=na*(na+1)/2;
#ifdef AGAVE_OPENMP
#pragma omp parallel for if(use_parallel) schedule(dynamic) reduction(+:evaluated,screened_count,coulomb_seconds,spherical_seconds)
#endif
      for (int pair=0;pair<ntarget;pair++)
      {
#ifdef AGAVE_OPENMP
        const int tid=use_parallel ? omp_get_thread_num() : 0;
#else
        const int tid=0;
#endif
        int a=0,offset=pair;
        while (offset>=na-a) { offset-=na-a; a++; }
        const int b=a+offset;
        const double bound_ab=screening ? SchwarzBound(a,b) : 0.0;
        for (int c=0;c<no;c++)
          for (int d=c;d<no;d++)
          {
            const double factor=(c==d ? 1.0 : 2.0);
            if (screening)
            {
              const double estimate=bound_ab*other->SchwarzBound(c,d)*
                                    BlockMaxAbs(density,oth[c],oth[d])*factor;
              if (estimate<screening_tolerance)
              {
                screened_count++;
                continue;
              }
            }
            const PhysicalClock::time_point integral_start=PhysicalClock::now();
            bool skip[2];
            integrators[tid]->Interaction(own[a].r,own[b].r,oth[c].r,oth[d].r,
                                          own[a].shell,own[b].shell,
                                          oth[c].shell,oth[d].shell,
                                          blocks[tid]->v,TOLNUM,skip,0,0,0);
            coulomb_seconds+=ElapsedSeconds(integral_start);
            const PhysicalClock::time_point contraction_start=PhysicalClock::now();
            AddCoulombBlock(own[a],own[b],oth[c],oth[d],*blocks[tid],
                             density,Jfrom[jspec],factor);
            const double contraction_seconds=ElapsedSeconds(contraction_start);
            if (basis->spherical_primary) spherical_seconds+=contraction_seconds;
            else coulomb_seconds+=contraction_seconds;
            evaluated++;
          }
      }
      Jfrom[jspec]->Symmetrize();
    }
    else
    {
      // Exact exchange couples different output blocks. Thread-local Fock
      // contributions avoid atomics and are reduced after all quartets.
      vector<Matrix*> localJ(nthreads,(Matrix*)0);
      vector< vector<Matrix*> > localK(nthreads,vector<Matrix*>(ActiveSpinBlocks(),(Matrix*)0));
      for (int t=0;t<nthreads;t++)
      {
        localJ[t]=new Matrix(basis->nco,basis->nco);
        for (int spin=0;spin<ActiveSpinBlocks();spin++)
          localK[t][spin]=new Matrix(basis->nco,basis->nco);
      }
      const int ntarget=na*na;
#ifdef AGAVE_OPENMP
#pragma omp parallel for if(use_parallel) schedule(dynamic) reduction(+:evaluated,screened_count,coulomb_seconds,exchange_seconds,spherical_seconds)
#endif
      for (int pair=0;pair<ntarget;pair++)
      {
#ifdef AGAVE_OPENMP
        const int tid=use_parallel ? omp_get_thread_num() : 0;
#else
        const int tid=0;
#endif
        const int a=pair/na;
        const int b=pair%na;
        const double bound_ab=screening ? SchwarzBound(a,b) : 0.0;
        for (int c=0;c<na;c++)
          for (int d=0;d<na;d++)
          {
            if (screening)
            {
              double pscale=BlockMaxAbs(density,own[c],own[d]);
              for (int spin=0;spin<ActiveSpinBlocks();spin++)
                pscale=std::max(pscale,BlockMaxAbs(*P[spin],own[c],own[b]));
              const double estimate=bound_ab*SchwarzBound(c,d)*pscale;
              if (estimate<screening_tolerance)
              {
                screened_count++;
                continue;
              }
            }
            const PhysicalClock::time_point integral_start=PhysicalClock::now();
            bool skip[2];
            integrators[tid]->Interaction(own[a].r,own[b].r,own[c].r,own[d].r,
                                          own[a].shell,own[b].shell,
                                          own[c].shell,own[d].shell,
                                          blocks[tid]->v,TOLNUM,skip,0,0,0);
            coulomb_seconds+=ElapsedSeconds(integral_start);
            const PhysicalClock::time_point coulomb_start=PhysicalClock::now();
            AddCoulombBlock(own[a],own[b],own[c],own[d],*blocks[tid],
                             density,localJ[tid],1.0);
            const double contraction_seconds=ElapsedSeconds(coulomb_start);
            if (basis->spherical_primary) spherical_seconds+=contraction_seconds;
            else coulomb_seconds+=contraction_seconds;
            const PhysicalClock::time_point exchange_start=PhysicalClock::now();
            AddExchangeBlock(own[a],own[b],own[c],own[d],*blocks[tid],
                              this,localK[tid]);
            exchange_seconds+=ElapsedSeconds(exchange_start);
            evaluated++;
          }
      }
      for (int t=0;t<nthreads;t++)
      {
        Jfrom[jspec]->Add(localJ[t]);
        for (int spin=0;spin<ActiveSpinBlocks();spin++) Kexact[spin]->Add(localK[t][spin]);
        delete localJ[t];
        for (int spin=0;spin<ActiveSpinBlocks();spin++) delete localK[t][spin];
      }
      Jfrom[jspec]->Symmetrize();
    }

    integral_quartets_evaluated+=evaluated;
    integral_quartets_screened+=screened_count;
    coulomb_quartets_evaluated+=evaluated;
    if (combined_exchange) exchange_quartets_evaluated+=evaluated;
    // The inner measurements are summed over OpenMP workers. Convert their
    // exclusive CPU work to the corresponding wall-time share so J+K remains
    // non-overlapping and comparable with the enclosing SCF wall timer.
    time_coulomb_build+=coulomb_seconds/double(std::max(1,nthreads));
    time_coulomb_from[jspec]=coulomb_seconds/double(std::max(1,nthreads));
    coulomb_quartets_from[jspec]=evaluated;
    time_exchange_build+=exchange_seconds/double(std::max(1,nthreads));
    time_spherical_transform+=spherical_seconds/double(std::max(1,nthreads));
    for (int spin=0;spin<ActiveSpinBlocks();spin++) F[spin]->Add(Jfrom[jspec]);
  }

  if (doex && !hydrogen_hartree_block)
    for (int spin=0;spin<ActiveSpinBlocks();spin++)
    {
      Kexact[spin]->Symmetrize();
      F[spin]->Add(Kexact[spin]);
    }
  for (int spin=0;spin<ActiveSpinBlocks();spin++) F[spin]->Symmetrize();
  SynchronizeRestrictedSpin();

  for (int t=0;t<nthreads;t++)
  {
    delete blocks[t];
    if (!(t==0 && nthreads==1)) delete integrators[t];
  }
}

void Species::ExactExchangeMatrix(double screening_tolerance,bool parallel)
{
  // Dedicated same-species exchange-only builder.  ADFT already contains the
  // global fitted Coulomb potential, so recomputing direct e-p/p-p Coulomb
  // blocks here would be both redundant and expensive.
  integral_quartets_evaluated=0;
  integral_quartets_screened=0;
  coulomb_quartets_evaluated=0;
  exchange_quartets_evaluated=0;
  time_coulomb_build=0.0;
  time_exchange_build=0.0;
  for (int spin=0;spin<ActiveSpinBlocks();spin++) Kexact[spin]->SetZero();

  vector<ShellRef> own=FlattenShells(basis);
  const int na=(int)own.size();
  if (na==0) return;
  const PhysicalClock::time_point exchange_start=PhysicalClock::now();

  const bool screening=screening_tolerance>0.0;
  if (screening) EnsureSchwarzBounds();

#ifdef AGAVE_OPENMP
  const bool use_parallel=parallel;
  const int nthreads=use_parallel ? omp_get_max_threads() : 1;
#else
  const bool use_parallel=false;
  const int nthreads=1;
  (void)parallel;
#endif

  vector<Integrator*> integrators(nthreads,(Integrator*)0);
  vector<IntegralBlock*> blocks(nthreads,(IntegralBlock*)0);
  vector< vector<Matrix*> > localK(nthreads,vector<Matrix*>(ActiveSpinBlocks(),(Matrix*)0));
  for (int t=0;t<nthreads;t++)
  {
    integrators[t]=(t==0 && nthreads==1) ? sys->gaussi : new Integrator();
    integrators[t]->SetInteraction(&GammaCoulomb);
    blocks[t]=new IntegralBlock;
    for (int spin=0;spin<ActiveSpinBlocks();spin++)
      localK[t][spin]=new Matrix(basis->nco,basis->nco);
  }

  long long evaluated=0,screened_count=0;
  const int ntarget=na*na;
#ifdef AGAVE_OPENMP
#pragma omp parallel for if(use_parallel) schedule(dynamic) reduction(+:evaluated,screened_count)
#endif
  for (int pair=0;pair<ntarget;pair++)
  {
#ifdef AGAVE_OPENMP
    const int tid=use_parallel ? omp_get_thread_num() : 0;
#else
    const int tid=0;
#endif
    const int a=pair/na;
    const int b=pair%na;
    const double bound_ab=screening ? SchwarzBound(a,b) : 0.0;
    for (int c=0;c<na;c++)
      for (int d=0;d<na;d++)
      {
        if (screening)
        {
          double pscale=0.0;
          for (int spin=0;spin<ActiveSpinBlocks();spin++)
            pscale=std::max(pscale,BlockMaxAbs(*P[spin],own[c],own[b]));
          const double estimate=bound_ab*SchwarzBound(c,d)*pscale;
          if (estimate<screening_tolerance)
          {
            screened_count++;
            continue;
          }
        }
        bool skip[2];
        integrators[tid]->Interaction(own[a].r,own[b].r,own[c].r,own[d].r,
                                      own[a].shell,own[b].shell,
                                      own[c].shell,own[d].shell,
                                      blocks[tid]->v,TOLNUM,skip,0,0,0);
        AddExchangeBlock(own[a],own[b],own[c],own[d],*blocks[tid],
                         this,localK[tid]);
        evaluated++;
      }
  }

  for (int t=0;t<nthreads;t++)
  {
    for (int spin=0;spin<ActiveSpinBlocks();spin++)
    {
      Kexact[spin]->Add(localK[t][spin]);
      delete localK[t][spin];
    }
    delete blocks[t];
    if (!(t==0 && nthreads==1)) delete integrators[t];
  }

  integral_quartets_evaluated=evaluated;
  integral_quartets_screened=screened_count;
  exchange_quartets_evaluated=evaluated;
  for (int spin=0;spin<ActiveSpinBlocks();spin++)
  {
    Kexact[spin]->Symmetrize();
    F[spin]->Add(Kexact[spin]);
    F[spin]->Symmetrize();
  }
  SynchronizeRestrictedSpin();
  time_exchange_build=ElapsedSeconds(exchange_start);
}

void Species::TwoParticleMatrixDF(bool response)
{
  const PhysicalClock::time_point three_center_start=PhysicalClock::now();
  time_three_center_fock_build=0.0;
  three_center_fock_shell_triples=0;
  three_center_fock_integrals=0;
  int i,ib,ibo,is,iso,j,jb,js,k,lla,llao,llb;
  bool skip;
  double ra[3],rb[3],rao[3];
  double blk[MAXNCO][MAXNCO][MAXNCO];
  size_t ispin,jspec;
  Array *xo;
  Shell *sa,*sb,*sao;
  Species *other;

  double cblk[nspin][MAXNCO][MAXNCO];

  xo = new Array(auxis->nco);
  // base esferica: se acumula en cartesianas y se transforma al final
  const bool sph=basis->spherical_primary;
  const int nc=sph ? basis->CartesianCount() : 1;
  vector<Matrix> fc(sph ? ActiveSpinBlocks() : 0,Matrix(nc,nc));
  for (size_t s=0;s<fc.size();s++) fc[s].SetZero();

  sys->gaussi->SetInteraction(&GammaCoulomb);

  for (jspec=0;jspec<sys->species.size();jspec++)
  {
    other = sys->species[jspec];
    other->GetAuxiliaryDensityVector(xo, CoulombFactor(other), response );
    int lca=0,lcb;

    // Effect of charges: repulsion or atraction
    for (ib=0;ib<(signed)basis->set.size();ib++)
    {
      basis->mol->atom[ib]->Double(ra);
      for (is=0;is<(signed)basis->set[ib]->shell.size();is++)
      {
        sa = basis->set[ib]->shell[is];
        lla = lca;
        lca += sa->nco;
        lcb = 0;
        for (jb=0;jb<(signed)basis->set.size();jb++)
        {
          basis->mol->atom[jb]->Double(rb);
          for (js=0;js<(signed)basis->set[jb]->shell.size();js++)
          {
            sb = basis->set[jb]->shell[js];
            llb = lcb;
            lcb += sb->nco;

            for (ispin=0;ispin<(size_t)ActiveSpinBlocks();ispin++)
              for (i=0;i<sa->nco;i++)
                for (j=0;j<sb->nco;j++)
                  cblk[ispin][i][j] = 0.0;

            for (ibo=0;ibo<(signed)auxis->set.size();ibo++)
            {
              auxis->mol->atom[ibo]->Double(rao);
              for (iso=0;iso<(signed)auxis->set[ibo]->shell.size();iso++)
              {
                sao = auxis->set[ibo]->shell[iso];
                llao = auxis->set[ibo]->ll+sao->ll;

                sys->gaussi->Interaction3(ra,rb,rao,sa,sb,sao,blk,skip,0,0);
                three_center_fock_shell_triples++;
                three_center_fock_integrals+=static_cast<long long>(sa->nco)*static_cast<long long>(sb->nco)*static_cast<long long>(sao->nco);

                for (ispin=0;ispin<(size_t)ActiveSpinBlocks();ispin++)
                  for (i=0;i<sa->nco;i++)
                    for (j=0;j<sb->nco;j++)
                      for (k=0;k<sao->nco;k++)
		        if (other==this)
			{
		          if (response)
                            cblk[ispin][i][j] += (xo->Value(llao+k)+
		  			       z1[ispin]->Value(llao+k))*
				               blk[i][j][k];
		          else
                            cblk[ispin][i][j] += (xo->Value(llao+k)+
				    	       z[ispin]->Value(llao+k))*
				               blk[i][j][k];
			}
		        else
                          cblk[ispin][i][j] += xo->Value(llao+k)*blk[i][j][k];
              }
            }
            for (ispin=0;ispin<(size_t)ActiveSpinBlocks();ispin++)
              for (i=0;i<sa->nco;i++)
                for (j=0;j<sb->nco;j++)
		{
		  if (sph)
                    fc[ispin].ShiftValue(lla+i,llb+j,cblk[ispin][i][j]);
		  else if (response)
                    F1[ispin]->ShiftValue(lla+i,llb+j,cblk[ispin][i][j]);
	          else
                    F[ispin]->ShiftValue(lla+i,llb+j,cblk[ispin][i][j]);
		}
          }
        }
      }
    }
  }
  for (size_t s=0;s<fc.size();s++)
  {
    Matrix half(basis->nco,nc),ao(basis->nco,basis->nco);
    basis->CartesianTransform(&fc[s],&half,true);
    half.Transpose();
    basis->CartesianTransform(&half,&ao,true);
    (response ? F1[s] : F[s])->Add(&ao);
  }
  delete xo;
  SynchronizeRestrictedSpin();
  time_three_center_fock_build=ElapsedSeconds(three_center_start);
}

void Species::GetDensityMatrix(Matrix *PO)
{
  PO->SetZero();
  for (int ispin=0;ispin<ActiveSpinBlocks();ispin++)
  {
    Matrix weighted(*P[ispin]);
    weighted.Scale(SpinWeight(ispin));
    PO->Add(&weighted);
  }
}

void Species::GetPulayMatrix(Matrix *W)
{
  int i,ispin,mu,nu;
  int nco = W->NCol();
  double moc[nco];

  W->SetZero();
  if (roks && Ftrue[ALPHA] && Ftrue[BETA])
  {
    // roks: W = C e C^T, e_qp = sum_s o_sp (C^T F_s C)_qp (multiplicadores de lagrange, simetrizados)
    const int n=nco;
    std::vector<double> e(size_t(n)*n,0.0),t(n);
    for (ispin=0;ispin<2;ispin++)
      for (int p=0;p<n;p++)
      {
        if (oo[ispin][p]==0.0) continue;
        for (int m=0;m<n;m++) { double v=0.0; for (int l=0;l<n;l++) v+=(*Ftrue[ispin])(m,l)*(*C[ALPHA])(l,p); t[m]=v; }
        for (int q=0;q<n;q++) { double v=0.0; for (int m=0;m<n;m++) v+=(*C[ALPHA])(m,q)*t[m]; e[size_t(q)*n+p]+=oo[ispin][p]*v; }
      }
    for (int q=0;q<n;q++) for (int p=0;p<n;p++) e[size_t(q)*n+p]=0.5*(e[size_t(q)*n+p]+e[size_t(p)*n+q]);
    for (int q=0;q<n;q++) for (int p=0;p<n;p++)
    {
      const double v=e[size_t(q)*n+p]; if (v==0.0) continue;
      for (int mu=0;mu<n;mu++) for (int nu=0;nu<n;nu++)
        W->ShiftValue(mu,nu,v*(*C[ALPHA])(mu,q)*(*C[ALPHA])(nu,p));
    }
    return;
  }
  for (ispin=0;ispin<ActiveSpinBlocks();ispin++)
  {
    for (i=0;i<nco;i++)
    {
      C[ispin]->GetColValues( i , moc );
      for (mu=0;mu<nco;mu++)
        for (nu=0;nu<nco;nu++)
          W->ShiftValue(mu,nu,SpinWeight(ispin)*oo[ispin][i]*moe[ispin][i]*moc[mu]*moc[nu]);
    }
  }
}

void Species::GetAuxiliaryDensityVector(Array *xs, double sf, bool response)
{
  size_t ispin;

  xs->SetZero();

  if (response)
    for (ispin=0;ispin<(size_t)ActiveSpinBlocks();ispin++)
    {
      Array weighted(*x1[ispin]);
      weighted.Scale(SpinWeight(ispin));
      xs->Add(&weighted);
    }
  else
    for (ispin=0;ispin<(size_t)ActiveSpinBlocks();ispin++)
      if (ParticleTarget(ispin)>0.0)
      {
        Array weighted(*x[ispin]);
        weighted.Scale(SpinWeight(ispin));
        xs->Add(&weighted);
      }

  xs->Scale( sf );
}

void Species::NewMOs()
{
  int dbas = basis->nco;

  Matrix T(dbas,dbas);

  for (int ispin=0;ispin<ActiveSpinBlocks();ispin++)
  {
    if (roks && ispin==BETA && nspin>1)   // ROKS: los mismos orbitales y energias para los dos espines
    {
      C[BETA]->Copy(C[ALPHA]);
      for (int i=0;i<dbas;i++) moe[BETA][i]=moe[ALPHA][i];
      continue;
    }
    // F' = X F X
    T.Copy(F[ispin]);
    Matrix sps(dbas,dbas);
    if (level_shift>0.0)   // F+b(S-SPS): sube los virtuales
    {
      Matrix sp(dbas,dbas);
      S->Multiply(P[ispin],&sp,true);
      sp.Multiply(S,&sps,true);
      for (int i=0;i<dbas;i++)
        for (int j=0;j<dbas;j++) T.ShiftValue(i,j,level_shift*((*S)(i,j)-sps(i,j)));
    }
    TransformMatrixBasis(&T,true,false);
    if (nullity)   // el espacio nulo de S va al final, no a energia cero
    {
      Matrix Q(*S);
      TransformMatrixBasis(&Q,true,false);
      for (int i=0;i<dbas;i++)
        for (int j=0;j<dbas;j++)
          T.ShiftValue(i,j,1.0e3*((i==j ? 1.0 : 0.0)-Q(i,j)));
    }

    // Diagonalization
    T.Diagonalize(&moe[ispin][0]);

    // Back transformation of coefficients
    X->Transpose();
    T.Multiply(X,C[ispin],false);
    X->Transpose();

    if (level_shift>0.0)   // moe = <i|F|i>, sin el desplazamiento
    {
      std::vector<double> c(dbas);
      for (int p=0;p<nmo[ispin];p++)
      {
        C[ispin]->GetColValues(p,&c[0]);
        double q=0.0;
        for (int i=0;i<dbas;i++)
          for (int j=0;j<dbas;j++) q+=c[i]*sps(i,j)*c[j];
        moe[ispin][p]-=level_shift*(1.0-q);
      }
    }
    //C[ispin]->PrintOut("ORBITALS",15,5);
  }
  SynchronizeRestrictedSpin();
}

void Species::NewDensity(double s)
{
  int i,mu,nu,dbas;
  dbas = basis->nco;
  s=std::max(0.0,std::min(1.0,s));
  std::vector<double> moc(dbas);

  for (int ispin=0;ispin<ActiveSpinBlocks();ispin++)
  {
    Matrix oldP(dbas,dbas);
    oldP.Copy(P[ispin]);
    Matrix newP(dbas,dbas);

    // M0: build P from the full occupation vector. At T=0 the entries are
    // exactly 0/1; Mermin M1/M2 may provide fractional Fermi occupations.
    for (i=0;i<nmo[ispin];i++)
    {
      if (std::fabs(oo[ispin][i])<1.0e-16) continue;
      C[ispin]->GetColValues(i,&moc[0]);
      for (mu=0;mu<dbas;mu++)
        for (nu=mu;nu<dbas;nu++)
          newP.ShiftValue(mu,nu,oo[ispin][i]*moc[mu]*moc[nu]);
    }
    newP.Symmetrize();

    P[ispin]->Copy(&oldP);
    P[ispin]->Scale(1.0-s);
    newP.Scale(s);
    P[ispin]->Add(&newP);
    P[ispin]->Symmetrize();

    double sumsq=0.0;
    density_change_max[ispin]=0.0;
    for (mu=0;mu<dbas;mu++)
      for (nu=0;nu<dbas;nu++)
      {
        const double diff=(*P[ispin])(mu,nu)-oldP(mu,nu);
        sumsq+=diff*diff;
        density_change_max[ispin]=std::max(density_change_max[ispin],std::fabs(diff));
      }
    // RMS AO-density change is substantially less basis-size dependent than
    // the previous maximum-element metric. The raw maximum is retained for diagnostics.
    density_change[ispin]=std::sqrt(sumsq/std::max(1,dbas*dbas));
  }
  SynchronizeRestrictedSpin();
}

void Species::RTDensity()
{
  // During a real-time predictor/corrector iteration Pnew contains the
  // candidate complex AO density.  Local adiabatic ADFT potentials depend
  // on the real-space density and therefore on the real part of Pnew in a
  // real AO basis.  Copy only the real part to the ordinary SCF storage;
  // the full complex matrix remains in Pnew for propagation diagnostics.
  for (int ispin=0;ispin<nspin;ispin++)
    if (Pnew[ispin] && P[ispin]) Pnew[ispin]->CopyRealMatrix(P[ispin],false,true);
}

void Species::RestoreRTCurrentDensity()
{
  for (int ispin=0;ispin<nspin;ispin++)
    if (Pcur[ispin] && P[ispin]) Pcur[ispin]->CopyRealMatrix(P[ispin],false,true);
}

void Species::AddElectricFieldToFock(const double *efield)
{
  if (!efield) return;
  // Length-gauge one-particle interaction V_ext(t) = -q E(t).r.
  // D[k] stores <mu|r_k|nu>. For an electron q=-1, the matrix contribution
  // is therefore +E_k D_k, matching the historical Agave convention.
  const double q=FieldFactor();
  for (int k=0;k<3;k++)
  {
    if (!D[k] || std::fabs(efield[k])<TOLNUM) continue;
    for (int ispin=0;ispin<nspin;ispin++)
      for (int i=0;i<F[ispin]->NRow();i++)
        for (int j=0;j<F[ispin]->NCol();j++)
          F[ispin]->ShiftValue(i,j,q*efield[k]*(*D[k])(i,j));
  }
  for (int ispin=0;ispin<nspin;ispin++) F[ispin]->Symmetrize();
}

double Species::RTHermiticityError(int ispin) const
{
  if (ispin<0 || ispin>=nspin || !Pcur[ispin]) return 0.0;
  const int n=Pcur[ispin]->NRow();
  double worst=0.0;
  for (int i=0;i<n;i++) for (int j=0;j<n;j++)
  {
    double rij,iij,rji,iji;
    Pcur[ispin]->GetValue(i,j,&rij,&iij);
    Pcur[ispin]->GetValue(j,i,&rji,&iji);
    const double dr=rij-rji;
    const double di=iij+iji;
    worst=std::max(worst,std::sqrt(dr*dr+di*di));
  }
  return worst;
}

double Species::RTImaginaryTraceError(int ispin) const
{
  if (ispin<0 || ispin>=nspin || !Pcur[ispin] || !S) return 0.0;
  const int n=Pcur[ispin]->NRow();
  double imag=0.0;
  for (int i=0;i<n;i++) for (int j=0;j<n;j++)
  {
    double r,im; Pcur[ispin]->GetValue(i,j,&r,&im);
    imag+=im*(*S)(j,i);
  }
  return std::fabs(imag);
}

double Species::RTIdempotencyError(int ispin) const
{
  if (ispin<0 || ispin>=nspin || !Pcur[ispin] || !S) return 0.0;
  const int n=Pcur[ispin]->NRow();
  std::vector<double> psr(n*n,0.0),psi(n*n,0.0);
  double pnorm2=0.0;
  for (int i=0;i<n;i++) for (int j=0;j<n;j++)
  {
    double pr,pi; Pcur[ispin]->GetValue(i,j,&pr,&pi);
    pnorm2+=pr*pr+pi*pi;
    for (int k=0;k<n;k++)
    {
      double pkr,pki; Pcur[ispin]->GetValue(i,k,&pkr,&pki);
      psr[i*n+j]+=pkr*(*S)(k,j);
      psi[i*n+j]+=pki*(*S)(k,j);
    }
  }
  double err2=0.0;
  for (int i=0;i<n;i++) for (int j=0;j<n;j++)
  {
    double rr=0.0,ri=0.0;
    for (int k=0;k<n;k++)
    {
      double pkr,pki; Pcur[ispin]->GetValue(k,j,&pkr,&pki);
      rr+=psr[i*n+k]*pkr-psi[i*n+k]*pki;
      ri+=psr[i*n+k]*pki+psi[i*n+k]*pkr;
    }
    double pr,pi; Pcur[ispin]->GetValue(i,j,&pr,&pi);
    const double dr=rr-pr, di=ri-pi;
    err2+=dr*dr+di*di;
  }
  return std::sqrt(err2)/std::max(1.0,std::sqrt(pnorm2));
}

void Species::EvaluateFittingCoefficients()
{
  time_fitting_vector=0.0;
  time_fitting_solve=0.0;
  for (int ispin=0;ispin<ActiveSpinBlocks();ispin++)
  {
    // x
    const PhysicalClock::time_point vector_start=PhysicalClock::now();
    FittingVector(basis,auxis,P[ispin],x[ispin]);
    time_fitting_vector+=ElapsedSeconds(vector_start);
    //rfm x->Add(y);
    const PhysicalClock::time_point solve_start=PhysicalClock::now();
    sys->SolveGxb(x[ispin]);
    time_fitting_solve+=ElapsedSeconds(solve_start);
  }
  SynchronizeRestrictedSpin();
}

/*
void Species::EvaluateFittingCoefficientsY()
{
  for (size_t ispin=0;ispin<spin.size();ispin++)
    spin[ispin]->EvaluateFittingCoefficientsY();
}
*/

void Species::ChangeNumber( double n, int spinid )
{
  npart[spinid] = int(std::floor(n+1.0e-9));
  frac[spinid] = std::max(0.0,n-npart[spinid]);
  if (frac[spinid]<1.0e-9) frac[spinid] = 0.0;
}

void Species::ChangeBasis(char *newbas)
{
  strcpy(basisname,newbas);
}

/*
void Species::ChangePPs(char *newpp)
{
  strcpy(ppname,newpp);
}
*/

int Species::TotalNumberOfParticles()
{
  int np;
  np= 0;
  for (int ispin=0;ispin<nspin;ispin++)
    np += npart[ispin];

  return np;
}

void Species::EvaluateDipoleMatrices()
{
  int dbas = basis->nco;

  for (int i=0;i<3;i++)
  {
    if (D[i]) delete D[i];
    D[i] = new Matrix(dbas,dbas);
  }
  OneParticleMatrix(basis,D[0],noshift,"dipole x");
  OneParticleMatrix(basis,D[1],noshift,"dipole y");
  OneParticleMatrix(basis,D[2],noshift,"dipole z");
}


void Species::TwoParticleIITensor(Species* other,int spina,int spinao,int p,vector<Matrix>& eri)
{
  bool skip[2];
  int dbas,dbaso;
  int i,ib,ibo,is,iso,j,jb,jbo,js,jso,k,l,lla,llao,llb,llbo,q;
  double ss;
  double ra[3],rao[3],rb[3],rbo[3];
  double blk[MAXNCO][MAXNCO][MAXNCO][MAXNCO];
  double cblk[MAXNCO][MAXNCO][MAXNCO];
  Shell *sa,*sao,*sb,*sbo;

  dbas = basis->nco;
  dbaso = other->basis->nco;

  double wp[dbas];
  C[spina]->GetColValues(p,wp);

  // Set as coulombic integrals
  sys->gaussi->SetInteraction(&GammaCoulomb);

  // Initialize
  for (size_t ieri=0;ieri<eri.size();ieri++)
    eri[ieri].SetZero();

  for (ibo=0;ibo<(signed)other->basis->set.size();ibo++)
  {
    other->basis->mol->atom[ibo]->Double(rao);
    for (jbo=0;jbo<(signed)other->basis->set.size();jbo++)
    {
      other->basis->mol->atom[jbo]->Double(rbo);
      for (iso=0;iso<(signed)other->basis->set[ibo]->shell.size();iso++)
      {
        sao = other->basis->set[ibo]->shell[iso];
        llao = other->basis->set[ibo]->ll + sao->ll;
        for (jso=0;jso<(signed)other->basis->set[jbo]->shell.size();jso++)
        {
          sbo = other->basis->set[jbo]->shell[jso];
          llbo = other->basis->set[jbo]->ll + sbo->ll;

          for (ib=0;ib<(signed)basis->set.size();ib++)
          {
            basis->mol->atom[ib]->Double(ra);
            for (is=0;is<(signed)basis->set[ib]->shell.size();is++)
            {
              sa = basis->set[ib]->shell[is];
              lla = basis->set[ib]->ll + sa->ll;

              // ( p mu | nu sigma )
              for (i=0;i<sao->nco;i++)
                for (j=0;j<sbo->nco;j++)
                  for (k=0;k<sa->nco;k++)
                    cblk[i][j][k] = 0.0;

              for (jb=0;jb<(signed)basis->set.size();jb++)
              {
                basis->mol->atom[jb]->Double(rb);
                for (js=0;js<(signed)basis->set[jb]->shell.size();js++)
                {
                  sb = basis->set[jb]->shell[js];
                  llb = basis->set[jb]->ll + sb->ll;

                  sys->gaussi->Interaction(rao,rbo,ra,rb,sao,sbo,sa,sb,blk,TOLNUM,skip,0,0,0);
                  for (i=0;i<sao->nco;i++)
                    for (j=0;j<sbo->nco;j++)
                      for (k=0;k<sa->nco;k++)
                      {
                        ss = 0.0;
                        for (l=0;l<sb->nco;l++)
                          ss += wp[llb+l]*blk[i][j][k][l];

                        cblk[i][j][k] += ss;
                      }
                }
              }

              // ( p mu | nu t )
              for (q=0;q<dbaso;q++)
                for (k=0;k<sa->nco;k++)
                  for (j=0;j<sbo->nco;j++)
                  {
                    ss = 0.0;
                    for (i=0;i<sao->nco;i++)
                      ss += cblk[i][j][k]*
                            (*other->C[spinao])(llao+i,q);
                    eri[q](lla+k,llbo+j) += ss;
                  }

            }
          }

        }
      }
    }
  }
  // ( p q | s t ) = < p s | q t >
  Matrix tmp(dbas,dbaso);
  for (q=0;q<dbaso;q++)
  {
    eri[q].Multiply(other->C[spinao],&tmp,true);
    C[spina]->Transpose();
    tmp.Multiply(C[spina],&eri[q],false);
    C[spina]->Transpose();
    // Effect of charges: repulsion or atraction
    eri[q].Scale( CoulombFactor(other));
  }
}

void Species::TransformMatrixBasis(Matrix* M,bool ortho,bool density)
{
  int drow = M->NCol();
  int dcol = M->NRow();

  Matrix T(drow,dcol);
  Matrix W(drow,dcol);

  // Select transformation matrix
  if (ortho!=density)
  {
    W.Copy(X);
  }
  else
  {
    T.SetZero();
    double noshift[3] = {0.0,0.0,0.0};
    OneParticleMatrix(basis,&T,noshift,"overlap");
    T.Multiply(X,&W,true);
  }

  // Apply transformation
  W.Transpose();
  M->Multiply(&W,&T,true);
  W.Transpose();
  T.Multiply(&W,M,false);
}

// Add up four center integrals to Fock matrix (Interaction)
void Species::AddInteraction(int ll1,int ll2,int ll3,int ll4,
                             int n1,int n2,int n3,int n4,
                             double b[MAXNCO][MAXNCO][MAXNCO][MAXNCO],
                             Matrix *PO,Matrix *target)
{
  for (int k=0;k<n3;k++)
    for (int l=0;l<n4;l++)
    {
      double p=(*PO)(ll3+k,ll4+l);
      for (int i=0;i<n1;i++)
        for (int j=0;j<n2;j++)
          target->ShiftValue(ll1+i,ll2+j,b[i][j][k][l]*p);
    }
}

void Species::AddExchange(int ll1,int ll2,int ll3,int ll4,
                          int n1,int n2,int n3,int n4,
                          double b[MAXNCO][MAXNCO][MAXNCO][MAXNCO],
                          Matrix **target)
{
  for (int k=0;k<n3;k++)
    for (int l=0;l<n4;l++)
      for (int i=0;i<n1;i++)
        for (int j=0;j<n2;j++)
          for (int ispin=0;ispin<nspin;ispin++)
          {
            double p=-(*P[ispin])(ll3+k,ll2+j);
            target[ispin]->ShiftValue(ll1+i,ll4+l,b[i][j][k][l]*p);
          }
}

void Species::FittingVector(Basis* basis, Basis* auxis,Matrix *W, Array* cvec)
{
  int i,ib,is,j,jb,js,k,kb,ks,lla,llb,llc;
  bool skip;
  double p;
  double ra[3],rb[3],rc[3];
  double blk[MAXNCO][MAXNCO][MAXNCO];
  Shell *sa,*sb,*sc;

  cvec->SetZero();

  // base esferica: densidad a cartesianas, integrales sin transformar
  Matrix cart(1,1);
  if (basis->spherical_primary)
  {
    const int nc=basis->CartesianCount();
    Matrix half(nc,basis->nco);
    basis->CartesianTransform(W,&half);
    half.Transpose();
    cart=Matrix(nc,nc);
    basis->CartesianTransform(&half,&cart);
    W=&cart;
  }
  int lca=0,lcb;

  // Interaction/exchange contributions
  for (ib=0;ib<(signed)basis->set.size();ib++)
  {
    ra[0] = basis->mol->atom[ib]->x;
    ra[1] = basis->mol->atom[ib]->y;
    ra[2] = basis->mol->atom[ib]->z;
    for (is=0;is<(signed)basis->set[ib]->shell.size();is++)
    {
      sa = basis->set[ib]->shell[is];
      lla = lca;
      lca += sa->nco;
      lcb = 0;
      for (jb=0;jb<(signed)basis->set.size();jb++)
      {
        rb[0] = basis->mol->atom[jb]->x;
        rb[1] = basis->mol->atom[jb]->y;
        rb[2] = basis->mol->atom[jb]->z;
        for (js=0;js<(signed)basis->set[jb]->shell.size();js++)
        {
          sb = basis->set[jb]->shell[js];
          llb = lcb;
          lcb += sb->nco;
          for (kb=0;kb<(signed)auxis->set.size();kb++)
          {
            rc[0] = auxis->mol->atom[kb]->x;
            rc[1] = auxis->mol->atom[kb]->y;
            rc[2] = auxis->mol->atom[kb]->z;
            for (ks=0;ks<(signed)auxis->set[kb]->shell.size();ks++)
            {
              sc = auxis->set[kb]->shell[ks];
              llc = auxis->set[kb]->ll+sc->ll;

              sys->gaussi->Interaction3(ra,rb,rc,sa,sb,sc,blk,skip,0,0);
              three_center_fit_shell_triples++;
              three_center_fit_integrals+=static_cast<long long>(sa->nco)*static_cast<long long>(sb->nco)*static_cast<long long>(sc->nco);

              for (i=0;i<sa->nco;i++)
                for (j=0;j<sb->nco;j++)
                {
                  p = (*W)(lla+i,llb+j);
                  for (k=0;k<sc->nco;k++)
                    cvec->ShiftValue(llc+k,blk[i][j][k]*p);
                }
            }
          }
        }
      }
    }
  }
}

void Species::BuildSpinDensityMatrix(Matrix *Q,int ll, int ul,int ispin)
{
  int i,mu,nu;
  int nco = Q->NCol();
  double moc[nco];

  Q->SetZero();
  for (i=ll;i<=ul;i++)
  {
    C[ispin]->GetColValues( i , moc );
    for (mu=0;mu<nco;mu++)
      for (nu=0;nu<nco;nu++)
        Q->ShiftValue(mu,nu,oo[ispin][i]*moc[mu]*moc[nu]);
  }
}

void Species::McWeeny(Matrix* F1,int ispin)
{
  int dbas,dh,dp,a,b,i,mu,nu;
  double s;

  dh = npart[ispin];
  dbas = basis->nco;
  dp = dbas - dh;
  Matrix mom(dh,dp);

  // Transform to MOs
  for (i=0;i<dh;i++)
  {
    for (a=0;a<dp;a++)
    {
      b = a + dh;
      s = 0.0;
      for (mu=0;mu<dbas;mu++)
        for (nu=0;nu<dbas;nu++)
          s += (*F1)(mu,nu)*(*C[ispin])(mu,i)*(*C[ispin])(nu,b);
      mom(i,a) = s;
    }
  }

  // Scale with eigenvalues
  for (i=0;i<dh;i++)
    for (a=0;a<dp;a++)
    {
      b = a + dh;
      mom(i,a) /= (moe[ispin][i]-moe[ispin][b]);
    }

  // Back transformation
  for (mu=0;mu<dbas;mu++)
  {
    for (nu=0;nu<dbas;nu++)
    {
      s = 0.0;
      for (i=0;i<dh;i++)
        for (a=0;a<dp;a++)
	{
          b = a + dh;
          s += mom(i,a)*((*C[ispin])(mu,i)*(*C[ispin])(nu,b)
                         +(*C[ispin])(mu,b)*(*C[ispin])(nu,i));
	}
      (*F1)(mu,nu) = s; // simetrica; igual a 2*sym del termino ocupado-virtual
    }
  }
}

// roks: diagonales mo de los fock reales fa,fb (mermin, i y a) y orbitales rotados por dominio
// (0 c-v: promedio, 1 c-o: beta, 2 o-v: alfa); en cada dominio se rediagonaliza el bloque de f de
// cada espacio, asi el denominador e_i-e_a es exacto dentro del dominio (gregorio 2012)
void Species::PrepareROKSResponse(void)
{
  const int n=basis->nco;
  const int nc=(int)std::lround(npart[BETA]),nt=(int)std::lround(npart[ALPHA]);
  std::vector<double> fm[2];
  for (int s=0;s<2;s++)
  {
    roks_fdiag[s].assign(n,0.0);
    fm[s].assign(size_t(n)*n,0.0);
    Matrix* Fm=Ftrue[s] ? Ftrue[s] : F[s];
    Matrix FC(n,n);
    for (int m=0;m<n;m++) for (int p=0;p<n;p++) { double t=0.0; for (int l=0;l<n;l++) t+=(*Fm)(m,l)*(*C[ALPHA])(l,p); FC(m,p)=t; }
    for (int q=0;q<n;q++) for (int p=0;p<n;p++) { double v=0.0; for (int m=0;m<n;m++) v+=(*C[ALPHA])(m,q)*FC(m,p); fm[s][size_t(q)*n+p]=v; }
    for (int p=0;p<n;p++) roks_fdiag[s][p]=fm[s][size_t(p)*n+p];
  }
  const int lim[3][4]={{0,nc,nt,n},{0,nc,nc,nt},{nc,nt,nt,n}};
  for (int d=0;d<3;d++)
  {
    roks_domC[d].assign(size_t(n)*n,0.0);
    roks_dome[d].assign(n,0.0);
    for (int m=0;m<n;m++) for (int p=0;p<n;p++) roks_domC[d][size_t(m)*n+p]=(*C[ALPHA])(m,p);
    for (int blk=0;blk<2;blk++)
    {
      const int p0=lim[d][2*blk],p1=lim[d][2*blk+1],nb=p1-p0;
      if (nb<1) continue;
      Matrix sub(nb,nb);
      for (int p=0;p<nb;p++) for (int q=0;q<nb;q++)
      {
        const size_t k=size_t(p0+p)*n+p0+q;
        sub(p,q)= d==0 ? 0.5*(fm[ALPHA][k]+fm[BETA][k]) : d==1 ? fm[BETA][k] : fm[ALPHA][k];
      }
      std::vector<double> e(nb);
      sub.Diagonalize(&e[0]);
      for (int p=0;p<nb;p++) roks_dome[d][p0+p]=e[p];
      for (int m=0;m<n;m++)
        for (int k=0;k<nb;k++)
        {
          double v=0.0;
          for (int p=0;p<nb;p++) v+=(*C[ALPHA])(m,p0+p)*sub(p,k);
          roks_domC[d][size_t(m)*n+p0+k]=v;
        }
    }
  }
}

// roks+mermin: la ocupacion estacionaria es fermi(<i|F_s|i>,mu_s) con los fock reales, no con la k efectiva;
// pone esas diagonales en moe (guardando las previas en save)
bool Species::SetROKSLevels(double save[2][MAXSTO])
{
  if (!roks || !Ftrue[ALPHA] || !Ftrue[BETA]) return false;
  PrepareROKSResponse();
  for (int s=0;s<2;s++) for (int p=0;p<basis->nco;p++) { save[s][p]=moe[s][p]; moe[s][p]=roks_fdiag[s][p]; }
  return true;
}

// orbitales rotados del dominio d como matriz ao x mo; e[p] sus energias de bloque
void Species::ROKSDomainOrbitals(int d,Matrix* Cd,std::vector<double>& e) const
{
  const int n=basis->nco;
  for (int m=0;m<n;m++) for (int p=0;p<n;p++) (*Cd)(m,p)=roks_domC[d][size_t(m)*n+p];
  e=roks_dome[d];
}

// roks: respuesta orbital por dominios c-o, c-v, o-v (gregorio 2012, eq 42-44).
// entra F1a,F1b (ao) y salen P1a (cv+ov) y P1b (cv+co) en las mismas matrices
void Species::McWeenyROKS(Matrix* F1a,Matrix* F1b)
{
  const int n=basis->nco;
  const int nc=(int)std::lround(npart[BETA]),nt=(int)std::lround(npart[ALPHA]);
  const int lim[3][4]={{0,nc,nt,n},{0,nc,nc,nt},{nc,nt,nt,n}};
  std::vector<double> pa(size_t(n)*n,0.0),pb(size_t(n)*n,0.0),e;
  Matrix Cd(n,n);
  for (int d=0;d<3;d++)
  {
    ROKSDomainOrbitals(d,&Cd,e);
    auto mo=[&](Matrix* F,int i,int a){ double s=0.0;
      for (int mu=0;mu<n;mu++) for (int nu=0;nu<n;nu++) s+=(*F)(mu,nu)*Cd(mu,i)*Cd(nu,a);
      return s; };
    for (int i=lim[d][0];i<lim[d][1];i++)
      for (int a=lim[d][2];a<lim[d][3];a++)
      {
        const double k=d==1 ? mo(F1b,i,a) : d==0 ? 0.5*(mo(F1a,i,a)+mo(F1b,i,a)) : mo(F1a,i,a);
        const double t=k/(e[i]-e[a]);
        for (int mu=0;mu<n;mu++) for (int nu=0;nu<n;nu++)
        {
          const double v=t*(Cd(mu,i)*Cd(nu,a)+Cd(mu,a)*Cd(nu,i));
          if (d!=1) pa[size_t(mu)*n+nu]+=v;
          if (d!=2) pb[size_t(mu)*n+nu]+=v;
        }
      }
  }
  for (int mu=0;mu<n;mu++) for (int nu=0;nu<n;nu++) { (*F1a)(mu,nu)=pa[size_t(mu)*n+nu]; (*F1b)(mu,nu)=pb[size_t(mu)*n+nu]; }
}

// This routine is valid for orthogonal and non-orthogonal
// as long as all of them are in the same representation
// Assuming real Fock/Kohn-Sham matrix
void Species::ExtrapolateRT()
{
  for (int i=0;i<nspin;i++)
  {
    // 1.5 Fcur - 0.5 Fold
    Fmid[i]->Copy(Fold[i]);
    Fmid[i]->Scale(-1.0);
    Fmid[i]->Add(Fcur[i]);
    Fmid[i]->Scale(0.5);
    Fmid[i]->Add(Fcur[i]);
  }
  /*
  if (F1mid)
  {
    F1mid->Copy(F1old);
    F1mid->Scale(-1.0);
    F1mid->Add(F1cur);
    F1mid->Scale(0.5);
    F1mid->Add(F1cur);
  }
  */
}

// This routine is valid for orthogonal and non-orthogonal
// as long as all of them are in the same representation
// Assuming real Fock/Kohn-Sham matrix
void Species::InterpolateRT()
{
  for (int i=0;i<nspin;i++)
  {
    // 0.5 Fcur + 0.5 Fold
    Fmid[i]->Copy(Fcur[i]);
    Fmid[i]->Add(Fnew[i]);
    Fmid[i]->Scale(0.5);
  }

  /*
  if (F1mid)
  {
    F1mid->Copy(F1cur);
    F1mid->Add(F1new);
    F1mid->Scale(0.5);
  }
  */
}

void Species::InitRT()
{
  int ispin;

  // Copy from active plot fields in non-orthogonal basis
  for (ispin=0;ispin<nspin;ispin++)
  {
    Pcur[ispin]->CopyRealMatrix(P[ispin],true,true);
    Fold[ispin]->Copy(F[ispin]);
    Fcur[ispin]->Copy(F[ispin]);
  }
}

// This routine is valid for orthogonal and non-orthogonal
// as long as all of them are in the same representation
// Assuming real Fock/Kohn-Sham matrix
void Species::UpdateRT(double *efield)
{
  int i,ispin;

  // Copy to active plot fields in non-orthogonal basis
  for (ispin=0;ispin<nspin;ispin++)
    Pnew[ispin]->CopyRealMatrix(P[ispin],false,true);

  EvaluateFittingCoefficients();

  for (ispin=0;ispin<nspin;ispin++)
  {
    F[ispin]->Copy(H);
    F[ispin]->PrintOut("Updated K",5,1);
  }

  for (i=0;i<3;i++)
    if (ABS(efield[i])>TOLNUM)
    {
      D[i]->Scale( efield[i] );
      for (ispin=0;ispin<nspin;ispin++)
        F[ispin]->Add(D[i]);
      D[i]->Scale( 1.0/efield[i] );
    }

  // Response
  /*
  P1new->CopyRealMatrix(P1,false,true);
  TransformMatrixBasis(P1,false,true);
  FittingVector(spec->basis,spec->auxis,P1,x1);
  spec->SolveGxb(x1);
  F1->SetZero(); // FIXME: Valid only for Fukui calculations
  */
}

void Species::PropagateRT(double tstep)
{
  if (nspin<1) return;

  // Self-consistent midpoint Magnus propagator in an orthonormal AO basis.
  // Crucially, Pcur is never transformed in place: every predictor/corrector
  // iteration starts from the same accepted P(t).
  for (int ispin=0;ispin<nspin;ispin++)
  {
    if (!Fmid[ispin] || !Pcur[ispin] || !Pnew[ispin]) continue;
    const int n=Fmid[ispin]->NRow();
    std::vector<double> eig(n,0.0);

    Matrix f_ortho(n,n);
    f_ortho.Copy(Fmid[ispin]);
    TransformMatrixBasis(&f_ortho,true,false);
    f_ortho.Diagonalize(&eig[0]); // eigenvectors are stored as rows

    ComplexMatrix U(n,n);
    U.SetZero();
    for (int mu=0;mu<n;mu++) for (int nu=0;nu<n;nu++)
    {
      double ur=0.0,ui=0.0;
      for (int k=0;k<n;k++)
      {
        // Matrix::Diagonalize stores eigenvectors as columns after its
        // LAPACK/transposition convention: F = V diag(e) V^T.
        const double vkmu=f_ortho(mu,k);
        const double vknu=f_ortho(nu,k);
        const double phase=tstep*eig[k];
        ur+=vkmu*std::cos(phase)*vknu;
        ui-=vkmu*std::sin(phase)*vknu; // exp(-i F dt)
      }
      U.SetValue(mu,nu,ur,ui);
    }

    ComplexMatrix p0(n,n);
    p0.Copy(Pcur[ispin]);
    TransformComplexMatrixBasis(&p0,true,true);

    ComplexMatrix tmp(n,n),udag(U),p1(n,n);
    U.Multiply(&p0,&tmp,true);
    // U is a symmetric matrix function of a real symmetric Fock matrix, so
    // U^dagger = U* and a simple complex conjugation is sufficient here.
    udag.Conjugate();
    tmp.Multiply(&udag,&p1,true);

    Pnew[ispin]->Copy(&p1);
    TransformComplexMatrixBasis(Pnew[ispin],false,true);
  }
}

void Species::SwitchRT()
{
  int i;

  for (i=0;i<nspin;i++)
  {
    Fold[i]->Copy(Fcur[i]);
    Fcur[i]->Copy(Fnew[i]);
    Pold[i]->Copy(Pcur[i]);
    Pcur[i]->Copy(Pnew[i]);

    // Copy real part to P
    Pnew[i]->CopyRealMatrix(P[i],false,true);
  }

  /*

  if (P1cur)
  {
    F1old->Copy(F1cur);
    F1cur->Copy(F1new);
    P1old->Copy(P1cur);
    P1cur->Copy(P1new);
  }
  */
}

void Species::TransformComplexMatrixBasis(ComplexMatrix* M,bool ortho,bool density)
{
  int dbas = M->NCol();

  Matrix R(dbas,dbas);

  M->CopyRealMatrix(&R,false,true);
  TransformMatrixBasis(&R,ortho,density);
  M->CopyRealMatrix(&R,true,true);

  M->CopyRealMatrix(&R,false,false);
  TransformMatrixBasis(&R,ortho,density);
  M->CopyRealMatrix(&R,true,false);
}

void Species::ReadAGV(const char*filename, int q)
{
}

void Species::ReadD2K(const char*filename, int q)
{
  ifstream f(filename);
  if ( f.fail() )
  {
    cout<<__FILE__<<__LINE__<<"Error opening file"<<endl;
    return;
  };

  char line[MAXSTR];
  char str[MAXSTR];
  double rval;
  int eindex,i,ispin,nblk,ll,qindex,ul;
  int dbas,ibas,ijump,jbas,n,njump;
  int multiplicity;

  // Orbitals
  dbas = basis->nco;
  for (int ispin=0;ispin<nspin;ispin++)
  {
    if (C[ispin]) delete C[ispin];
    C[ispin] = new Matrix(dbas,dbas);
    nmo[ispin] = dbas;
  }

  if (q>0) // FIXME: Should read number from deMon2k output, assuming npart=1
  {
    npart[ALPHA] = 1;
    npart[BETA] = 0;
  }

  while (f.getline(line,MAXSTR))
  {
    string stringLine=line;
    if (q==0)
    {
      eindex=stringLine.find(" NUMBER OF ELECTRONS:");
      if((eindex>=0)&&(eindex<(signed)stringLine.size()))
      {
        int nel = atoi(&line[21]);
        int nb =  (nel + 1 - multiplicity)/2;
        int na = nel - nb;
        npart[ALPHA] = na;
        npart[BETA] = nb;
      }
      eindex=stringLine.find(" MULTIPLICITY:");
      if ((eindex>=0)&&(eindex<(signed)stringLine.size()))
      {
        multiplicity = atoi(&line[14]);
      }
    }
    eindex=stringLine.find(" MO COEFFICIENTS");
    qindex=stringLine.find(" COEFFICIENTS FOR QUANTUM PARTICLE");
    nblk = 0;
    if(q==0&&(eindex>=0)&&(eindex<(signed)stringLine.size()))
    {
      nblk = 5;
      njump = 3;
    }
    else if(q>0&&(qindex>=0)&&(qindex<(signed)stringLine.size()))
    {
      nblk = 6;
      njump = 0;
    }
    if (nblk==0) continue;
    ll = 0;
    ul = MIN(ll + nblk-1,dbas-1);
    while(ul>=ll)
    {
      for (jbas = ll; jbas <= ul; jbas++)
      {
        f>>n;
        if (n-jbas!=1) break;
      }
      if (q==0)
      {
        // Energies
        for (jbas = ll; jbas <= ul; jbas++)
        {
          f>>str;
	}
        // Occupations
        for (jbas = ll; jbas <= ul; jbas++)
        {
          f>>str;
	}
      }
      //ul = jbas-1;
      for (ibas=0;ibas<dbas;ibas++)
      {
        f>>n;
	for (int ijump=0;ijump<njump;ijump++)
   	  f>>str;
	/*
        if (n-ibas!=1)
	{
          cout << "UPS: something went wrong on reading"<<endl;
          cout << str << endl;
          cout << "n= "<<n<<" ibas = "<<ibas<<endl;
          exit(0);
        }
	*/
        for (jbas = ll; jbas <= ul; jbas++)
        {
          f >> rval;
          C[0]->SetValue(ibas,jbas,rval); // FIXME: Loading only alphas
        }
      }
      ll = ul+1;
      ul = MIN(ll + nblk-1,dbas-1);
    }
  }
  f.close();

  // Build density matrix
  for (ispin=0;ispin<nspin;ispin++)
  {
    for (i=0;i<npart[ispin];i++)
      oo[ispin][i] = 1.0;
    for (i=npart[ispin];i<dbas;i++)
      oo[ispin][i] = 0.0;
    if (frac[ispin]>0.0 && npart[ispin]<dbas) oo[ispin][npart[ispin]] = frac[ispin];
  }
  for (int ispin=0;ispin<nspin;ispin++)
  {
    if (P[ispin]) delete P[ispin];
    P[ispin] = new Matrix(dbas,dbas);
  }
  NewDensity(1.0);


};

void Species::EvaluateCharges(double *rcharges, char* popan, bool response)
{
  int dbas,i,iset,ishl,j,lla;
  double s;
  Shell *sa;

  dbas = basis->nco;
  Matrix *S = new Matrix(dbas,dbas);

  // Mulliken population analysis
  double noshift[3] = {0.0,0.0,0.0};
  OneParticleMatrix(basis,S,noshift,"overlap");

  // Memory allocation
  if (condensed) delete[] condensed;
  condensed = new double[mol->Natom()];

  for (iset=0;iset<(signed)basis->set.size();iset++)
  {
    condensed[iset] = 0.0;
    for (ishl=0;ishl<(signed)basis->set[iset]->shell.size();ishl++)
    {
      sa = basis->set[iset]->shell[ishl];
      lla = basis->set[iset]->ll + sa->ll;
      for (i=0;i<sa->nco;i++)
      {
        s = 0.0;
        for (j=0;j<dbas;j++)
        {
          for (int ispin=0;ispin<nspin;ispin++)
            s += (*P[ispin])(lla+i,j)*(*S)(lla+i,j);
        }
        condensed[iset] += s;
      }
    }
  }
  delete S;

  // Copy result
  for (iset=0;iset<(signed)basis->set.size();iset++)
    rcharges[iset] = condensed[iset]*Charge();
}
