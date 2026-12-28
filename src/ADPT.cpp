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
#include <cmath>
#include <cstring>
#include <algorithm>
#include <limits>
#include <stdexcept>
#include <iostream>
#include <numeric>
#include <sstream>

#include <lapacke.h>

#include <ADPT.h>
#include <ADFT.h>
#include <Array.h>
#include <Atom.h>
#include <Basis.h>
#include <Evaluator.h>
//#include <Gradient.h>
#include <Math.h>
#include <Matrix.h>
#include <PII.h>
#include <QM.h>
#include <SCF.h>
#include <Set.h>
#include <Shell.h>
#include <Species.h>
#include <Structure.h>
#include <System.h>

using namespace std;

ADPT::ADPT(QM *iqm)
{
  qm = iqm;
  sys = qm->sys;

  if (!qm->adft)
  {
    cout << "No ADFT found, ADPT should not be called"<<endl;
    return;
  }

  R = 0;

  pii = new PII(sys);
}

bool ADPT::PrepareLinearResponse(void)
{
  int big,dabas,lla,llb;
  size_t ispec,ispin,jspec,jspin;
  Matrix *A,*f,*tmp;

  dabas = sys->auxis_unique->nco;

  A = new Matrix(dabas,dabas);
  f = new Matrix(dabas,dabas);
  tmp = new Matrix(dabas,dabas);

  big = 0;
  for (ispec=0;ispec<sys->species.size();ispec++)
    big += dabas*sys->species[ispec]->nspin;

  if (R) delete R;
  R = new Matrix(big,big);

  lla = 0;
  for (ispec=0;ispec<sys->species.size();ispec++)
  {
    const bool roks=sys->species[ispec]->IsROKS();
    if (roks) sys->species[ispec]->PrepareROKSResponse();
    Matrix Acv(dabas,dabas),Aco(dabas,dabas),Aov(dabas,dabas);
    if (roks)
    {
      // dominios de roks: c-v, c-o, o-v (gregorio 2012, eq 47-49)
      const int nc=(int)std::lround(sys->species[ispec]->npart[BETA]);
      const int nt=(int)std::lround(sys->species[ispec]->npart[ALPHA]);
      const int nm=sys->species[ispec]->basis->nco;
      BuildPolarizationDomain(&Acv,ispec,0,0,nc,nt,nm);
      BuildPolarizationDomain(&Aco,ispec,1,0,nc,nc,nt);
      BuildPolarizationDomain(&Aov,ispec,2,nc,nt,nt,nm);
    }
    for (ispin=0;ispin<sys->species[ispec]->nspin;ispin++)
    {
      // la fila ispin suma sus matrices de acople A_t por espin t del mismo ensamble (uhf: solo t=ispin)
      for (size_t t=0;t<sys->species[ispec]->nspin;t++)
      {
        if (roks)
        {
          // fila a: A^cv/2 (t=a,b) + A^ov (t=a); fila b: A^cv/2 (t=a,b) + A^co (t=b)
          A->Copy(&Acv); A->Scale(0.5);
          if (t==ispin) A->Add(ispin==ALPHA ? &Aov : &Aco);
        }
        else
        {
          if (t!=ispin) continue;
          BuildPolarizationMatrix(A,ispec,ispin);
        }
        A->PrintOut("A",15,5);
        A->Scale( -1.0 );

        llb = 0;
        for (jspec=0;jspec<sys->species.size();jspec++)
        {
          for (jspin=0;jspin<sys->species[jspec]->nspin;jspin++)
          {
            // coulomb: el signo sale de las cargas de las dos especies
            tmp->Copy(A);
            tmp->Scale(sys->species[ispec]->CoulombFactor(sys->species[jspec]));
            R->ShiftedAdd( tmp, lla, llb  );
            // Kernel: f
            qm->adft->KernelMatrix(f,ispec,jspec,t,jspin);
            f->PrintOut("Kernel",15,5);
            // G^{-1} f
            f->Multiply(sys->GI,tmp,false);
            tmp->PrintOut("G^-1 f",15,5);
            // - A G^{-1} f
            tmp->Multiply(A,f,false);
            f->PrintOut("A G^-1 f",15,5);

            R->ShiftedAdd( f, lla, llb  );
            llb += dabas;
          }
        }
      }
      lla += dabas;
    }
  }
  delete A;
  delete f;
  delete tmp;

  R->PrintOut("RESPONSE MATRIX",15,5);
  if (!InvertResponseMatrix(*R,big)) return false;
  R->PrintOut("INVERTED RESPONSE MATRIX",15,5);
  return true;
}

void ADPT::LinearResponse(double *b, double *x1)
{
  R->VectorMultiply(b,x1);
}

// Polarization matrix 
void ADPT::BuildPolarizationMatrix(Matrix* A,int ispec,int ispin)
{
  int a,dabas,dbas,dh,i,k,l;
  double term;

  dh = sys->species[ispec]->npart[ispin];
  dbas = sys->species[ispec]->basis->nco;
  dabas = A->NRow();

  A->SetZero();

  Matrix eris(dabas,dbas);
  for (i=0;i<dh;i++)
  {
    pii->EvaluateMOERI3(i,sys->species[ispec]->basis,sys->auxis_unique,
		        sys->species[ispec]->C[ispin],eris);
    for (k=0;k<dabas;k++)
      for (l=0;l<dabas;l++)
        for (a=dh;a<dbas;a++)
	{
          term = eris(k,a)*eris(l,a)/
               (sys->species[ispec]->moe[ispin][i]-
		sys->species[ispec]->moe[ispin][a]);
          A->ShiftValue(k,l,term);
	}
  }
}



// acople A restringido a excitaciones i en [i0,i1) -> a en [a0,a1)
void ADPT::BuildPolarizationDomain(Matrix* A,int ispec,int dom,int i0,int i1,int a0,int a1)
{
  const int dabas=A->NRow(),dbas=sys->species[ispec]->basis->nco;
  A->SetZero();
  Matrix eris(dabas,dbas),Cd(dbas,dbas);
  std::vector<double> e;
  sys->species[ispec]->ROKSDomainOrbitals(dom,&Cd,e);
  for (int i=i0;i<i1;i++)
  {
    pii->EvaluateMOERI3(i,sys->species[ispec]->basis,sys->auxis_unique,&Cd,eris);
    for (int k=0;k<dabas;k++)
      for (int l=0;l<dabas;l++)
        for (int a=a0;a<a1;a++)
          A->ShiftValue(k,l,eris(k,a)*eris(l,a)/(e[i]-e[a]));
  }
}

// menor |autovalor| de M=1/2+G^-1 R: invariante al reescalar cada especie
// 1/2 sin respuesta; hacia 0 (inestabilidad) el error crece 0.5/|autovalor|
static const double RESPONSE_EIGENVALUE_LIMIT=1.0e-5,RESPONSE_EIGENVALUE_WARNING=0.05;
static bool ResponseEigenvalue(const Matrix& a,int n,double& closest,double& lowest)
{
  Matrix m(a);
  std::vector<double> wr(n),wi(n);
  if (LAPACKE_dgeev(LAPACK_ROW_MAJOR,'N','N',n,m.values,n,&wr[0],&wi[0],0,n,0,n)!=0) return false;
  closest=lowest=std::numeric_limits<double>::infinity();
  for (int i=0;i<n;i++)
  {
    if (std::hypot(wr[i],wi[i])<std::fabs(closest)) closest=(wr[i]<0.0 ? -1.0 : 1.0)*std::hypot(wr[i],wi[i]);
    lowest=std::min(lowest,wr[i]);
  }
  return true;
}

bool ADPT::InvertResponseMatrix(Matrix& r, int n)
{
  // (G/2+R)x=b en el espacio que retiene la metrica, como el scf:
  // (1/2+G^-1 R)x=G^-1 b. con R^T R la condicion va al cuadrado y alfa se pierde
  const int m=sys->GI->NRow();
  Matrix left(n,n),right(n,n);
  left.SetZero(); right.SetZero();
  for (int ll=0;ll<n;ll+=m)
    for (int i=0;i<m;i++)
    {
      double *row=left.values+size_t(ll+i)*n;
      for (int k=0;k<m;k++)
      {
        const double g=(*sys->GI)(i,k),*src=r.values+size_t(ll+k)*n;
        right(ll+i,ll+k)=g;
        for (int j=0;j<n;j++) row[j]+=g*src[j];
      }
      row[ll+i]+=0.5;
    }
  double closest=0.0,lowest=0.0;
  bool ok=ResponseEigenvalue(left,n,closest,lowest) && std::fabs(closest)>RESPONSE_EIGENVALUE_LIMIT;
  std::ostringstream value; value << closest;
  cout << "ADPT: response eigenvalue closest to zero " << value.str() << ", lowest " << lowest << " (0.5 without response)" << endl;
  if (ok)
    try { Matrix x=left.Solve(right,InversionSolver::LU); r.Copy(&x); }
    catch (const std::runtime_error& e) { cout << "ADPT: " << e.what() << endl; ok=false; }
  if (!ok)
  {
    qm->adpt_refusal="the response matrix is singular (eigenvalue "+value.str()+"): the SCF solution is at an instability or the XC kernel diverges.";
    cout << "ADPT ERROR: " << qm->adpt_refusal << endl;
    return false;
  }
  if (std::fabs(closest)<RESPONSE_EIGENVALUE_WARNING)
    cout << "WARNING: ADPT response eigenvalue " << value.str() << " is close to zero: SCF errors grow by " << int(0.5/std::fabs(closest)) << " and the results may be meaningless." << endl;
  if (lowest<0.0)   // signo: ya cruzo la inestabilidad, hay otra solucion mas baja
    cout << "WARNING: ADPT response has a negative eigenvalue (" << lowest << "): the SCF solution is unstable. Check a lower-energy (unrestricted) solution." << endl;
  return true;
}

void ADPT::x1ToP1(int perturbation_type)
{
  size_t ispec,ispin;

  // x1 => z1
  x1Toz1();

  for (ispec=0;ispec<sys->species.size();ispec++)
  {
    if (perturbation_type==orbital_occupation)
      for (ispin=0;ispin<sys->species[ispec]->nspin;ispin++)
        sys->species[ispec]->F1[ispin]->SetZero();
    else if (perturbation_type==alchemical)
    {
      int dbas = sys->species[ispec]->basis->nco;
      Matrix tmp(dbas,dbas);
      double shift[3] = {0.0,0.0,0.0};
      sys->species[ispec]->OneParticleMatrix(sys->species[ispec]->basis,&tmp,shift,perturbation_label);
      tmp.Scale(sys->species[ispec]->FieldFactor());
      for (ispin=0;ispin<sys->species[ispec]->nspin;ispin++)
        sys->species[ispec]->F1[ispin]->Copy(&tmp);
    }

    // x1,z1 => F1: Coulomb + XC
    sys->species[ispec]->TwoParticleMatrixDF(true);
    if (ispec<VK.size())
      for (ispin=0;ispin<VK[ispec].size();ispin++)
        sys->species[ispec]->F1[ispin]->Add(&VK[ispec][ispin]);

    // F1 => P1, good while P1 is traced to a symmetric matrix
    if (sys->species[ispec]->IsROKS())
    {
      for (ispin=0;ispin<2;ispin++) sys->species[ispec]->P1[ispin]->Copy(sys->species[ispec]->F1[ispin]);
      sys->species[ispec]->McWeenyROKS(sys->species[ispec]->P1[ALPHA],sys->species[ispec]->P1[BETA]);
      continue;
    }
    for (ispin=0;ispin<sys->species[ispec]->nspin;ispin++)
    {
      sys->species[ispec]->P1[ispin]->Copy(
                  sys->species[ispec]->F1[ispin]);
      sys->species[ispec]->McWeeny(
   	          sys->species[ispec]->P1[ispin],ispin);
    }
  }
}

void ADPT::CondensedFukui(int speca,bool hole,std::vector<double> &out)
{
  Species *sp=sys->species[speca];
  const int natom=sys->mol->Natom();
  Matrix *fm=hole?sp->FUKUIL:sp->FUKUIR;
  out.assign(natom,0.0);
  if (!fm || !sp->S || !sp->basis) return;
  for (int ia=0;ia<natom;ia++)
    for (int mu=sp->basis->set[ia]->ll;mu<=sp->basis->set[ia]->ul;mu++)
      for (int nu=0;nu<sp->basis->nco;nu++) out[ia]+=(*fm)(mu,nu)*(*sp->S)(nu,mu);
}

// eta_ij = <h|F1|h>, h: ultimo orbital ocupado de js
double ADPT::Hardness(int js,int spin)
{
  Species *q=sys->species[js];
  const int orb=q->npart[spin]-(q->frac[spin]>0.0 ? 0 : 1);
  if (orb<0 || !q->F1[spin]) return 0.0;
  double v=0.0;
  for (int i=0;i<q->basis->nco;i++) for (int j=0;j<q->basis->nco;j++)
    v+=(*q->F1[spin])(i,j)*(*q->C[spin])(i,orb)*(*q->C[spin])(j,orb);
  return v;
}

double ADPT::FukuiTrace(int js,bool hole)
{
  Species *q=sys->species[js];
  Matrix *g=hole?q->FUKUIL:q->FUKUIR;
  double tr=0.0;
  if (g && q->S)
    for (int i=0;i<q->basis->nco;i++) for (int j=0;j<q->basis->nco;j++) tr+=(*g)(i,j)*(*q->S)(j,i);
  return tr;
}

// Descriptores conceptuales: HOMO/LUMO de la especie y espin pedidos
bool ADPT::Conceptual(int type,int spin,ConceptualSet &out)
{
  out=ConceptualSet();
  const int is=sys->FindSpeciesIndex(type);
  if (is<0) return false;
  Species *sp=sys->species[is];
  if (spin<0 || spin>=(int)sp->nspin) return false;
  const int homo=sp->npart[spin]-1,lumo=sp->npart[spin];
  if (homo<0 || lumo>=sp->nmo[spin]) return false;
  out.type=type; out.spin=spin;
  out.energy=qm->scf->Energy();
  out.eps_homo=sp->moe[spin][homo];
  out.eps_lumo=sp->moe[spin][lumo];
  out.n_atoms=sys->mol->Natom();
  for (int pass=0;pass<2;pass++)
  {
    const int orb=pass==0?homo:lumo;
    double v=0.0;
    if (!ParticleBindingEnergy(type,spin,orb,&v)) return false;
    (pass==0?out.I:out.A)=v;
    std::vector<double> &cf=(pass==0?out.fm:out.fp);
    std::vector<double> &tr=(pass==0?out.trace_m:out.trace_p);
    CondensedFukui(is,pass==0,cf);
    tr.assign(sys->species.size(),0.0);
    for (size_t js=0;js<sys->species.size();js++) tr[js]=FukuiTrace(js,pass==0);
  }
  out.ok=true;
  if (out.Eta()>1.0e-12) sp->global_softness=1.0/(2.0*out.Eta());
  return true;
}

// Polarizabilidad estatica: H^l = -q D (campo electrico), alpha_ij = sum q tr(P1_j D_i)
bool ADPT::Polarizability(double alpha[3][3])
{
  const char *lab[3]={"dipole x","dipole y","dipole z"};
  const int dabas=sys->auxis_unique->nco;
  int big=0;
  bool exact=false;
  for (size_t is=0;is<sys->species.size();is++)
  {
    exact=exact || ExactExchangeSpecies(is);
    big+=dabas*sys->species[is]->nspin;
  }
  VK.clear();
  converged=true;
  std::vector<double> bvec(big),xvec(big);
  for (int j=0;j<3;j++)
  {
    strcpy(perturbation_label,lab[j]);
    int ll=0;
    for (size_t is=0;is<sys->species.size();is++)
    {
      Species *sp=sys->species[is];
      const int dbas=sp->basis->nco;
      Matrix H(dbas,dbas);
      double shift[3]={0.0,0.0,0.0};
      sp->OneParticleMatrix(sp->basis,&H,shift,perturbation_label);
      H.Scale(sp->FieldFactor());
      Matrix pa(dbas,dbas),pb(dbas,dbas);
      if (sp->IsROKS()) { pa.Copy(&H); pb.Copy(&H); sp->McWeenyROKS(&pa,&pb); }
      for (size_t isp=0;isp<sp->nspin;isp++)
      {
        Matrix tmp(dbas,dbas);
        if (sp->IsROKS()) tmp.Copy(isp==ALPHA ? &pa : &pb);
        else { tmp.Copy(&H); sp->McWeeny(&tmp,isp); }
        Array v(dabas);
        sp->FittingVector(sp->basis,sp->auxis,&tmp,&v);
        for (int k=0;k<dabas;k++) bvec[ll+k]=0.5*v.Value(k);
        ll+=dabas;
      }
    }
    LinearResponse(&bvec[0],&xvec[0]);
    ll=0;
    for (size_t is=0;is<sys->species.size();is++)
      for (size_t isp=0;isp<sys->species[is]->nspin;isp++)
      {
        sys->species[is]->x1[isp]->SetZero();
        for (int k=0;k<dabas;k++) sys->species[is]->x1[isp]->ShiftValue(k,xvec[ll+k]);
        ll+=dabas;
      }
    if (exact)
    {
      ExchangeResponse(bvec,-1,0,0,alchemical);
      if (!converged) return false;
    }
    else x1ToP1(alchemical);
    for (int i=0;i<3;i++)
    {
      double s=0.0;
      for (size_t is=0;is<sys->species.size();is++)
      {
        Species *sp=sys->species[is];
        Matrix D(sp->basis->nco,sp->basis->nco);
        double shift[3]={0.0,0.0,0.0};
        sp->OneParticleMatrix(sp->basis,&D,shift,lab[i]);
        for (size_t isp=0;isp<sp->nspin;isp++) s-=sp->FieldFactor()*sp->P1[isp]->QTrace(&D);
      }
      alpha[i][j]=s;
    }
  }
  return true;
}


// protones con K exacto en el scf (el bloque de hartree no tiene K)
bool ADPT::ExactExchangeSpecies(int is)
{
  Species *sp=sys->species[is];
  return (sp->type==PROTON || sp->type==HYDROGEN) && sp->CoulombFactor(sp)!=0.0 &&
         qm->scf && qm->scf->ProtonExactExchange();
}

// punto fijo P1 -> -K[P^F+P1] -> x1 -> P1 con diis (problema lineal)
void ADPT::ExchangeResponse(const vector<double>& b0,int speca,int spina,Matrix* frontier,int type)
{
  const int dabas=sys->auxis_unique->nco,ns=sys->species.size();
  vector< vector<double> > trial,resid;
  vector<double> x(b0.size()),v;     // v: P1 de las especies con K
  double err=1.0;
  for (int it=0;it<40 && err>1.0e-8;it++)
  {
    vector<double> b(b0);
    size_t off=0;
    int ll=0;
    VK.assign(ns,vector<Matrix>());
    for (int is=0;is<ns;is++)
    {
      Species *sp=sys->species[is];
      const int n=sp->basis->nco;
      if (ExactExchangeSpecies(is))
      {
        vector<Matrix> keepP,keepF,keepK;
        for (size_t s=0;s<sp->nspin;s++)
        {
          keepP.push_back(*sp->P[s]); keepF.push_back(*sp->F[s]); keepK.push_back(*sp->Kexact[s]);
          sp->P[s]->SetZero();
          if (!v.empty()) copy(v.begin()+off,v.begin()+off+n*n,sp->P[s]->values);
          off+=n*n;
          if (is==speca && (int)s==spina) sp->P[s]->Add(frontier);
        }
        sp->ExactExchangeMatrix(0.0,false);
        for (size_t s=0;s<sp->nspin;s++)
        {
          VK[is].push_back(*sp->Kexact[s]);
          *sp->P[s]=keepP[s]; *sp->F[s]=keepF[s]; *sp->Kexact[s]=keepK[s];
          Matrix dp(VK[is][s]);
          sp->McWeeny(&dp,s);
          Array fit(dabas);
          sp->FittingVector(sp->basis,sp->auxis,&dp,&fit);
          for (int k=0;k<dabas;k++) b[ll+s*dabas+k]+=0.5*fit.Value(k);
        }
      }
      ll+=dabas*sp->nspin;
    }
    LinearResponse(&b[0],&x[0]);
    ll=0;
    for (int is=0;is<ns;is++)
      for (size_t s=0;s<sys->species[is]->nspin;s++,ll+=dabas)
        copy(x.begin()+ll,x.begin()+ll+dabas,sys->species[is]->x1[s]->values);
    x1ToP1(type);
    vector<double> w;
    for (int is=0;is<ns;is++) if (ExactExchangeSpecies(is))
      for (size_t s=0;s<sys->species[is]->nspin;s++)
      {
        Matrix *p=sys->species[is]->P1[s];
        w.insert(w.end(),p->values,p->values+p->NRow()*p->NCol());
      }
    if (v.empty()) v.assign(w.size(),0.0);
    vector<double> r(w);
    err=0.0;
    for (size_t i=0;i<r.size();i++) { r[i]-=v[i]; err=max(err,fabs(r[i])); }
    trial.push_back(w); resid.push_back(r);
    const int m=trial.size();
    Matrix B(m+1,m+1),rhs(m+1,1);
    B.SetZero(); rhs.SetZero(); rhs(m,0)=1.0;
    for (int i=0;i<m;i++)
    {
      for (int j=0;j<m;j++)
        B(i,j)=inner_product(resid[i].begin(),resid[i].end(),resid[j].begin(),0.0)/max(err*err,1.0e-300);
      B(i,m)=B(m,i)=1.0;
    }
    Matrix c(m+1,1);
    try { c=B.Solve(rhs,InversionSolver::LU); }
    catch (const std::runtime_error&) { err=1.0; break; }   // diis singular: no converge
    fill(v.begin(),v.end(),0.0);
    for (int i=0;i<m;i++) for (size_t k=0;k<v.size();k++) v[k]+=c(i,0)*trial[i][k];
  }
  converged=(err<=1.0e-8);
  if (!converged) cout << "ADPT WARNING: exact-exchange response not converged, max dP = " << err << endl;
}

/////////////////////////
// FUKUI
bool ADPT::ParticleBindingEnergy(int typea,int spina,int orba,double *ie)
{
  int big,ibas,jbas,ll,dabas,dbas,speca;
  double *bvec,*xvec;
  size_t ispec,ispin;

  speca = sys->FindSpeciesIndex(typea);
  if (speca<0)
  {
    cout << "Requested species does not exist"<<endl;
    return false;
  }

  dbas = sys->species[speca]->basis->nco;
  if (orba>=dbas)
  {
    cout << "Requested orbital is out of range"<<endl;
    return false;
  }

  // Produce zero for out of range
  bool found = false;
  for (ispin=0;ispin<sys->species[speca]->nspin;ispin++)
    if (spina==ispin) found = true;
  if (!found)
  {
    cout << "Requested spin does not exist"<<endl;
    return false;
  }

  converged=true;
  qm->adpt_refusal.clear();
  // f_xc ~ rho^-2/3 del espin vacio diverge: sin respuesta lineal ahi
  if (typea==ELECTRON && sys->species[speca]->npart[spina]<=0)
  {
    qm->adpt_refusal=string("spin ")+(spina==BETA?"BETA":"ALPHA")+" has no electrons; the XC kernel diverges there and the linear response is not defined (use Delta SCF).";
    cout << "ADPT ERROR: " << qm->adpt_refusal << endl;
    return false;
  }

  dabas = sys->auxis_unique->nco;

  big = 0;
  for (ispec=0;ispec<sys->species.size();ispec++)
    big += dabas*sys->species[ispec]->nspin;

  bvec = new double[big];
  xvec = new double[big];

  Array spin_bvec(dabas);

  // Prepare perturbation vector bvec
  ll = 0;
  for (ispec=0;ispec<sys->species.size();ispec++)
  {
    for (ispin=0;ispin<sys->species[ispec]->nspin;ispin++)
    {
      spin_bvec.SetZero();
      if ((speca==ispec)&&(spina==ispin))
      {
        // Fronzen orbitals Fukui matrix
        Matrix tmp(dbas,dbas);
        double holdocc = sys->species[ispec]->oo[spina][orba];
        sys->species[ispec]->oo[spina][orba] = 1.0;
        sys->species[ispec]->BuildSpinDensityMatrix(&tmp,orba,orba,spina);
        tmp.PrintOut("FRONTIER",15,5);
        sys->species[ispec]->oo[spina][orba] = holdocc;
        sys->species[ispec]->FittingVector(sys->species[ispec]->basis,
			sys->species[ispec]->auxis,&tmp,&spin_bvec);
      }
      for (ibas=0;ibas<dabas;ibas++)
        bvec[ll+ibas] = 0.5*spin_bvec.Value(ibas);
      ll += dabas;
    }
  }

  VK.clear();
  converged=true;
  const vector<double> b0(bvec,bvec+big);
  // Response: Obtain x1
  LinearResponse(bvec,xvec);
  ll = 0;
  for (ispec=0;ispec<sys->species.size();ispec++)
  {
    for (ispin=0;ispin<sys->species[ispec]->nspin;ispin++)
    {
      sys->species[ispec]->x1[ispin]->SetZero();
      for (ibas=0;ibas<dabas;ibas++)
      {
        sys->species[ispec]->x1[ispin]->ShiftValue(ibas,xvec[ll+ibas]);
      }

      ll += dabas;
    }
  }
  delete[] bvec;
  delete[] xvec;

  bool exact=false;
  for (ispec=0;ispec<sys->species.size();ispec++) exact=exact || ExactExchangeSpecies(ispec);
  if (exact)
  {
    Matrix pf(dbas,dbas);
    const double keep=sys->species[speca]->oo[spina][orba];
    sys->species[speca]->oo[spina][orba]=1.0;
    sys->species[speca]->BuildSpinDensityMatrix(&pf,orba,orba,spina);
    sys->species[speca]->oo[spina][orba]=keep;
    ExchangeResponse(b0,speca,spina,&pf,orbital_occupation);
  }
  // x1 => F1 => P1
  else x1ToP1(orbital_occupation);
  for (ispec=0;ispec<sys->species.size();ispec++)
  {
    sys->species[speca]->F1[spina]->PrintOut("F1",15,5);
    sys->species[speca]->P1[spina]->PrintOut("P1",15,5);
  }
  
  // I (hueco): -e + F1/2; A (virtual): -e - F1/2; F1 = respuesta a dn=+1
  const double half = (sys->species[speca]->npart[spina]>orba) ? 0.5 : -0.5;
  Species *spo = sys->species[speca];
  *ie = -(spo->IsROKS() ? spo->ROKSOrbitalEnergy(spina,orba) : spo->moe[spina][orba]);
  for (ibas=0;ibas<dbas;ibas++)
    for (jbas=0;jbas<dbas;jbas++)
      *ie += half*(*sys->species[speca]->F1[spina])(ibas,jbas)*
             (*sys->species[speca]->C[spina])(ibas,orba)*
             (*sys->species[speca]->C[spina])(jbas,orba);

  // Fukui completa: dP/dN = P^F + P^R. P1 es la relajacion (P^R); la densidad
  // frontera P^F solo pertenece a la especie perturbada.
  const bool hole = (sys->species[speca]->npart[spina]>orba);
  Matrix frontier(dbas,dbas);
  const double holdocc = sys->species[speca]->oo[spina][orba];
  sys->species[speca]->oo[spina][orba] = 1.0;
  sys->species[speca]->BuildSpinDensityMatrix(&frontier,orba,orba,spina);
  sys->species[speca]->oo[spina][orba] = holdocc;

  for (ispec=0;ispec<sys->species.size();ispec++)
  {
    Species *sp = sys->species[ispec];
    sp->response_status[2]=converged?1:2;   // P1
    if (!keep_fukui) continue;
    const int n = sp->basis->nco;
    Matrix **target = hole ? &sp->FUKUIL : &sp->FUKUIR;
    sp->response_status[hole?0:1]=converged?1:2;
    if (!converged || (int)ispec!=speca) sp->global_softness=0.0;   // S sin respaldo
    delete *target; *target=0;
    if (!converged) continue;   // sin certificar no se guarda el campo
    *target = new Matrix(n,n);
    (*target)->SetZero();
    for (ispin=0;ispin<sp->nspin;ispin++)
      (*target)->Add(sp->P1[ispin]);
    if ((int)ispec==speca) (*target)->Add(&frontier);
  }
  sys->TouchFieldData();
  return converged;
}


void ADPT::x1Toz1()
{
  int dabas;
  double *z1local;
  size_t ispec,jspec,ispin,jspin;
  Matrix *tmp;

  dabas = sys->auxis_unique->nco;
  Matrix f(dabas,dabas);
  z1local = new double[dabas];
  tmp = new Matrix(dabas,dabas);

  for (ispec=0;ispec<sys->species.size();ispec++)
  {
    for (ispin=0;ispin<sys->species[ispec]->nspin;ispin++)
    {
      // x1 => z1
      sys->species[ispec]->z1[ispin]->SetZero();
      for (jspec=0;jspec<sys->species.size();jspec++)
      {
        for (jspin=0;jspin<sys->species[jspec]->nspin;jspin++)
        {
          qm->adft->KernelMatrix(&f,ispec,jspec,ispin,jspin);
          // G^{-1} f
          f.Multiply(sys->GI,tmp,false);
          tmp->VectorMultiply(sys->species[jspec]->x1[jspin]->values,z1local);
          sys->species[ispec]->z1[ispin]->Add(z1local);
	}
      }
    }
  }

  delete z1local;
  delete tmp;
}



    /*
    for (iatom=0;iatom<natom;iatom++)
    {
      for (icc=0;icc<3;icc++)
      {
	//s1[i];
      }
    }
    */
  /*
    for (ispin=0;ispin<sys->species[ispec]->spin.size();ispin++)
    {
    */
  /*
      ll += dabas;
    }
  }
  */

  /*
  delete bvec;
  delete xvec;


  // x1 => F1 => P1
  // rfm x1ToP1(geometrical);
  
}
*/

