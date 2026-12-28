#include <RelaxedScan.h>
#include <QM.h>
#include <SCF.h>
#include <OPT.h>
#include <Atom.h>
#include <System.h>
#include <Structure.h>
#include <Checkpoint.h>
#include <sstream>
#include <iomanip>

using namespace std;
RelaxedScan::RelaxedScan(QM* q):qm(q),active(false),completed(false),next_point(false),point(0) {}
int RelaxedScan::Total() const { return axes.empty()?0:axes[0].points*(axes.size()==2?axes[1].points:1); }

bool RelaxedScan::Start(string& error)
{
  if(active) { error="A scan is already active"; return false; }
  if(!qm->setup || !qm->scf->Converged()) { error="A converged SCF reference is required"; return false; }
  if(axes.empty() || axes.size()>2) { error="Choose one or two coordinates"; return false; }
  for(const auto& a:axes)if(!a.Valid(qm->sys->mol->Natom(),error))return false;
  if(Total()>100000) { error="Scan exceeds 100000 points"; return false; }
  qm->results.optimizing=qm->results.scanning=true; qm->results.UpdateModel(qm);
  qm->results.initial_state.clear();   // parte del SCF convergido
  if(!Checkpoint::CaptureInitial(qm,&error))return false;
  ostringstream options; qm->opt->WriteSettings(options); opt_settings=options.str();
  for(size_t i=0;i<axes.size();++i) {
    ostringstream s; s<<setprecision(17)<<axes[i].Name();
    for(int a:axes[i].atoms)s<<' '<<a+1;
    s<<' '<<axes[i].first<<' '<<axes[i].last<<' '<<axes[i].points;
    qm->results.settings["scan_axis_"+to_string(i+1)]=s.str();
  }
  qm->results.settings["scan_mode"]="RELAXED";
  qm->results.settings["scan_units"]="bohr,radian; atom indices one based";
  qm->results.settings["scan_order"]="axis 2 varies fastest; previous relaxed geometry seeds next point";
  point=1; active=true; completed=false; next_point=false;
  if(!PreparePoint(error)) { active=false; status=error; Save(); return false; }
  status="running"; return true;
}
bool RelaxedScan::PreparePoint(string& error)
{
  GeometryConstraints c; c.axes=axes;
  int second=axes.size()==2?axes[1].points:1;
  c.targets.push_back(axes[0].Target((point-1)/second));
  if(axes.size()==2)c.targets.push_back(axes[1].Target((point-1)%second));
  vector<double> xyz;
  for(Atom* a:qm->sys->mol->atom) { xyz.push_back(a->x); xyz.push_back(a->y); xyz.push_back(a->z); }
  if(!c.Retract(xyz,error))return false;
  // Test rank even if the requested values already match the geometry.
  vector<double> probe(xyz.size(),0); if(!c.Project(xyz,probe,error))return false;
  qm->results.scan_point=point; qm->results.opt_cycle=0;
  for(size_t a=0;a<qm->sys->mol->atom.size();++a)for(int k=0;k<3;++k)qm->sys->mol->atom[a]->SetValue(k,xyz[3*a+k]);
  qm->PrepareForSCF(false);
  if(!qm->setup) { error="Scan SCF preparation failed"; return false; }
  qm->scf->SeekConvergence();
  if(!qm->scf->Converged()) { error="Scan point SCF did not converge"; qm->results.CaptureGeometry(qm,false,error); return false; }
  qm->opt->Setup(); istringstream options(opt_settings);
  if(!qm->opt->ReadSettings(options)) { error="Invalid scan optimization settings"; return false; }
  qm->opt->constraints=c;
  return true;
}
void RelaxedScan::Save()
{
  string error;
  const string base=qm->opt->OutputBase();
  bool ok=qm->results.WriteCSV(base,&error);
  if(qm->setup)ok=Checkpoint::Save(qm,(base+".agvchk").c_str(),&error)&&ok;
  if(!ok) { status="output_failure: "+error; active=false; completed=false; }
}
void RelaxedScan::Step()
{
  if(!active)return;
  if(next_point) {
    ++point; next_point=false;
    string error;
    if(!PreparePoint(error)) { status=error; active=false; Save(); return; }
  }
  qm->opt->Step();
  if(qm->opt->Converged() || qm->opt->Stopped()) {
    const bool ok=qm->opt->Converged();
    status=ok?"point_converged":qm->opt->LastReason();
    qm->results.CaptureGeometry(qm,ok,"scan_point_"+status);
    GeometryFrame& f=qm->results.trajectory.back();
    f.targets=qm->opt->constraints.targets;
    for(const ScanAxis& axis:axes) { double v=0; if(axis.Value(f.xyz,v))f.achieved.push_back(v); }
    ResultTable report(qm,"scan_points");
    report<<"cycle,point,converged,energy_Eh,coordinate,requested,achieved,residual,threshold,status,kind,atoms\n";
    for(size_t i=0;i<f.targets.size() && i<f.achieved.size();++i) {
      double residual=std::fabs(axes[i].Difference(f.targets[i],f.achieved[i]));
      report<<qm->opt->Cycle()<<','<<point<<','<<ok<<','<<setprecision(17)<<f.energy<<','<<i+1<<','<<f.targets[i]<<','<<f.achieved[i]<<','<<residual<<','<<qm->opt->constraints.tolerance<<','<<(ok&&residual<qm->opt->constraints.tolerance?"PASS":"FAIL")<<','<<axes[i].Name()<<',';
      for(size_t k=0;k<axes[i].atoms.size();++k)report<<(k?"-":"")<<axes[i].atoms[k]+1;
      report<<'\n';
    }
    report.close();
    { // residual of each restricted coordinate, as a criterion of the point
      ResultTable crit(qm,"opt_criteria");
      crit<<"cycle,term,value,threshold,status,unit\n";
      for(size_t i=0;i<f.targets.size() && i<f.achieved.size();++i) {
        const double residual=std::fabs(axes[i].Difference(f.targets[i],f.achieved[i]));
        crit<<qm->opt->Cycle()<<",scan_residual,"<<setprecision(17)<<residual<<','<<qm->opt->constraints.tolerance<<','<<(ok&&residual<qm->opt->constraints.tolerance?"PASS":"FAIL")<<','<<(axes[i].kind==ScanAxis::Distance?"bohr":"rad")<<'\n';
      }
      crit.close();
    }
    if(!ok)active=false; // An unfinished point is never labelled as a PES minimum.
    else if(point==Total()) { active=false; completed=true; status="completed"; }
    else next_point=true;
  }
  Save();
}
