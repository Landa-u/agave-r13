#ifndef AGV_RUN_ARCHIVE_H
#define AGV_RUN_ARCHIVE_H

#include <ios>
#include <map>
#include <sstream>
#include <set>
#include <string>
#include <vector>

class QM;

// Owns results for one calculation, including nested SCFs during OPT/SCAN.
// Logical tables are retained in the checkpoint and rendered as per-section
// LaTeX reports.  The three CSVs remain as a compatibility export in R10.1.
struct ResultBlock
{
  std::string name, text;
  int scf_run, opt_cycle, scan_point;
};

struct GeometryFrame
{
  int cycle, scan_point;
  double energy;
  bool scf_converged, opt_converged, accepted;
  std::string reason;
  std::vector<double> xyz, targets, achieved;
};

class RunArchive
{
public:
  RunArchive();
  std::string model, initial_state;
  int scf_run, opt_cycle, scan_point;
  bool optimizing, scanning;
  bool recording=true;
  std::vector<ResultBlock> blocks;
  std::vector<GeometryFrame> trajectory;
  std::map<std::string,std::string> settings;
  void Clear();
  void UpdateModel(QM*);
  static std::string ModelWarning(QM*);   // funcional experimental o base de positron corta
  void Add(const std::string&,const std::string&);
  void CompactRun(int);   // intento de scf abandonado: deja los ciclos 1, multiplos de 10 y el ultimo
  void CaptureGeometry(QM*,bool,const std::string&);
  bool WriteCSV(const std::string&,std::string* error=0) const;
  bool WriteTeX(const std::string&,std::string* error=0) const;
  // One CSV per logical table: <prefix>_<table>.csv (same text the producers wrote; repeated blocks share one header).
  bool ExportTables(const std::string& prefix,bool overwrite,std::string* error=0,const std::set<std::string>* keep=0) const;   // keep: files not to overwrite
  // <outdir>/ (default <prefix>_resultados/): every file of the run beside <prefix>, the input file, and whatever the archive can regenerate; zip=true also writes <outdir>.zip.
  bool SaveAll(const std::string& prefix,const std::string& input_file,bool zip,const std::string& outdir,std::string* error=0) const;
  // Reads only the RunArchive of a .agvchk (no QM needed).
  static bool ReadFromCheckpoint(const std::string& path,RunArchive& out,std::string* error=0);
  void Write(std::ostream&) const;
  bool Read(std::istream&,std::string* error=0);
};

// Transitional adapter: existing producers supply their full tables without
// creating process-global files. Rows carry the owning calculation context.
class ResultTable : public std::ostringstream
{
public:
  ResultTable(QM*,const std::string&,std::ios_base::openmode=std::ios::out);
  ~ResultTable();
  void close();
private:
  QM *qm;
  std::string name;
  bool closed;
};

#endif
