// Gate demon2k-2: NVE molecular dynamics (src/MD.h) on the energy + gradient contract.
// Gate demon2k-3: the same with a Nose-Hoover chain (src/NoseHoover.h).
// Gate demon2k-7: statistics, g(r) and Lindemann (src/MDAnalysis.h), on the run or on stored records.
// Usage: md_run <job.inp> <steps> <dt fs> <T K> <seed> [warm] [reverse] [vel=<file, bohr per a.u. of time>] [nhc=<links>] [freq=<cm-1>] [analysis options]
//        md_run chain   (the chain alone, on the first step of the deMon2k run h2o_nvt)
//        md_run stats <records> [analysis options]   (first line: the element of each atom; then per step: step T K Epot conserved Etot x y z ..., bohr)
// Analysis options: first=<step> rdf=<A>-<B> rmax=<angstrom> width=<angstrom>
// Writes md_steps.csv, md_trajectory.xyz, md_statistics.csv and, with rdf=, md_rdf.csv in the working directory.
#include <Atom.h>
#include <Element.h>
#include <Engine.h>
#include <JobManager.h>
#include <MD.h>
#include <MDAnalysis.h>
#include <NoseHoover.h>
#include <QM.h>
#include <Structure.h>
#include <System.h>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <sstream>
using namespace std;

static bool Configure(MDAnalysis& an,int argc,char** argv)
{
  string rdf,error; double rmax=10.0,width=0.01;
  for (int i=2;i<argc;i++)
  {
    if (!strncmp(argv[i],"first=",6)) an.first_step=atoi(argv[i]+6);
    if (!strncmp(argv[i],"rdf=",4)) rdf=argv[i]+4;
    if (!strncmp(argv[i],"rmax=",5)) rmax=atof(argv[i]+5);
    if (!strncmp(argv[i],"width=",6)) width=atof(argv[i]+6);
  }
  if (rdf.empty()) return true;
  const size_t dash=rdf.find('-');
  if (dash==string::npos || !an.SetRDF(rdf.substr(0,dash),rdf.substr(dash+1),rmax,width,error)) { printf("FAILURE rdf %s\n",error.c_str()); return false; }
  return true;
}

static void Report(const MDAnalysis& an,int argc,char** argv)
{
  ofstream stats("md_statistics.csv");
  an.WriteStatistics(stats);
  for (int i=2;i<argc;i++) if (!strncmp(argv[i],"rdf=",4)) { ofstream rdf("md_rdf.csv"); an.WriteRDF(rdf); printf("RDF_OUTSIDE %ld\n",an.RDFOutside()); }
}

int main(int argc,char** argv)
{
  if (argc>=3 && !strcmp(argv[1],"stats"))
  {
    ifstream in(argv[2]); string line,word; vector<string> elements;
    if (!in) { printf("FAILURE records: cannot read %s\n",argv[2]); return 1; }
    getline(in,line); istringstream head(line);
    while (head>>word) elements.push_back(word);
    MDAnalysis an(elements);
    if (!Configure(an,argc,argv)) return 1;
    int step; double T,K,V,C,E; vector<double> x(3*elements.size());
    while (in>>step>>T>>K>>V>>C>>E)
    {
      for (size_t i=0;i<x.size();i++) in>>x[i];
      if (!in) { printf("FAILURE records: step %d is short\n",step); return 1; }
      an.Add(step,T,K,V,E,C,x);   // x has the size of the first line
    }
    Report(an,argc,argv);
    return 0;
  }
  if (argc==2 && !strcmp(argv[1],"chain"))
  {
    // deMon2k: 9 degrees of freedom, 300 K, 1500 cm-1, 3 links, 0.5 fs, Q1 halved.  First call at 300 K, second at 422.43338 K.
    NoseHoover nh(300.0);
    nh.Setup(9);
    nh.Q[0]*=0.5;
    const double kb=3.166811563e-6,dt=0.5*41.341373335;
    vector<double> m(1,1.0),v(1,sqrt(9*kb*300.0));
    nh.HalfStep(v,m,dt);
    v[0]=sqrt(9*kb*422.43338);
    nh.HalfStep(v,m,dt);
    printf("CHAIN %.6f %.6f %.8e %.8e %.8e %.8f\n",nh.Q[0],nh.Q[1],nh.xi[0],nh.xi[1],nh.vxi[1],v[0]*v[0]/(9*kb));
    return 0;
  }
  if (argc<6) return 2;
  const int steps=atoi(argv[2]);
  bool warm=false,reverse=false; const char* velocities=0; int links=-1; double freq=1500.0;
  for (int i=6;i<argc;i++) { warm=warm||!strcmp(argv[i],"warm"); reverse=reverse||!strcmp(argv[i],"reverse"); if (!strncmp(argv[i],"vel=",4)) velocities=argv[i]+4;
    if (!strncmp(argv[i],"nhc=",4)) links=atoi(argv[i]+4); if (!strncmp(argv[i],"freq=",5)) freq=atof(argv[i]+5); }
  System* sys=new System();
  JobManager jm(sys,argv[1]);
  if (!jm.input_valid || !jm.qm || !jm.qm->setup) { printf("FAILURE setup\n"); return 1; }
  QMEngine engine(jm.qm);
  engine.warm_start=warm;
  vector<double> mass; vector<string> labels;
  for (int a=0;a<engine.Natom();a++) { mass.push_back(ELEMENT_MASS[sys->mol->atom[a]->atomic_number]); labels.push_back(ELEMENT_SYMBOL[sys->mol->atom[a]->atomic_number]); }
  MD md(&engine,mass);
  md.timestep_fs=atof(argv[3]);
  if (velocities)
  {
    ifstream in(velocities); vector<double> v; double q;
    while (in>>q) v.push_back(q);
    if (!md.SetVelocities(v)) { printf("FAILURE velocities: %d values for %d atoms\n",(int)v.size(),engine.Natom()); return 1; }
  }
  else md.RandomVelocities(atof(argv[4]),(unsigned)atol(argv[5]));
  NoseHoover bath(atof(argv[4]),freq,links);
  if (links>=0) md.bath=&bath;
  printf("DOF %d\n",md.DegreesOfFreedom());
  const vector<double> x0=md.x;
  ofstream table("md_steps.csv"),xyz("md_trajectory.xyz");
  MD::WriteHeader(table);
  string error; long cycles=0;
  if (!md.Start(error)) { printf("FAILURE %s\n",error.c_str()); return 1; }
  md.WriteRow(table,md.rows.back()); md.WriteFrame(xyz,labels);
  MDAnalysis an(labels);
  if (!Configure(an,argc,argv)) return 1;
  for (int pass=0;pass<(reverse?2:1);pass++)
  {
    for (int s=0;s<steps;s++)
    {
      if (!md.Step(error)) { printf("FAILURE step %d: %s\n",(int)md.rows.size(),error.c_str()); return 1; }
      cycles+=engine.LastSCFCycles();
      md.WriteRow(table,md.rows.back()); md.WriteFrame(xyz,labels);
      const MD::Row& r=md.rows.back();
      if (!an.Add(r.step,r.temperature,r.kinetic,r.potential,r.total,r.conserved,md.x)) { printf("FAILURE analysis: coordinates and elements differ in size\n"); return 1; }
    }
    if (reverse && pass==0) for (size_t i=0;i<md.v.size();i++) md.v[i]=-md.v[i];
  }
  Report(an,argc,argv);
  double back=0.0;
  for (size_t i=0;i<x0.size();i++) back=max(back,fabs(md.x[i]-x0[i]));
  printf("GRADIENT_COMPLETE %d\n",md.gradient_complete?1:0);
  printf("SCF_CYCLES %ld\nRETURN_DISTANCE %.3e\n",cycles,back);
  return 0;
}
