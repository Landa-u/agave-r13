#ifndef AGV_RELAXED_SCAN_H
#define AGV_RELAXED_SCAN_H
#include <GeometryConstraints.h>
#include <string>
#include <vector>
class QM;

class RelaxedScan
{
public:
  explicit RelaxedScan(QM*);
  std::vector<ScanAxis> axes;
  bool Start(std::string&);
  void Step();
  void Reset() { active=false; completed=false; next_point=false; point=0; status="ready"; }
  bool Active() const { return active; }
  bool Completed() const { return completed; }
  const std::string& Status() const { return status; }
  int Point() const { return point; }
  int Total() const;
private:
  QM* qm;
  bool active,completed,next_point;
  int point;
  std::string status,opt_settings;
  bool PreparePoint(std::string&);
  void Save();
};
#endif
