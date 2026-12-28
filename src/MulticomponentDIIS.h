#ifndef AGV_MULTICOMPONENT_DIIS_H
#define AGV_MULTICOMPONENT_DIIS_H

#include <memory>
#include <vector>
#include <string>

class Matrix;
class System;

class MulticomponentDIIS
{
  public:
    MulticomponentDIIS();

    void Configure(bool enabled,int start_cycle,int max_history,
                   double coefficient_limit,double regularization);
    void Reset();

    bool Enabled() const;
    int HistorySize() const;

    // Stores the current physical Fock matrices and their coupled SCF
    // residuals. Restricted blocks retain their physical spin multiplicity
    // in the coupled norm, so removing a mirrored beta block cannot change
    // electron/proton DIIS weighting.
    double Push(System *sys,int cycle);

    // Replaces every active Fock matrix with the common-coefficient DIIS
    // extrapolation. Returns false if the small DIIS system is singular or
    // unsafe, in which case the caller should fall back to damping.
    bool Extrapolate(System *sys,std::vector<double> *coefficients=0);

    static double GlobalResidualRMS(System *sys);
    static std::vector<double> BlockResidualRMS(System *sys);
    const std::vector<double>& LastCoefficients() const;
    const std::string& LastStatus() const;
    double LastMaxCoefficient() const;
    double LastConditionProxy() const;

  private:
    struct Entry
    {
      std::vector< std::shared_ptr<Matrix> > fock;
      std::vector< std::shared_ptr<Matrix> > residual;
      std::vector<int> dimensions;
      std::vector<double> weights;
    };

    bool enabled_;
    int start_cycle_;
    int max_history_;
    double coefficient_limit_;
    double regularization_;
    int current_cycle_;
    std::vector< std::shared_ptr<Entry> > history_;
    std::vector<double> last_coefficients_;
    std::string last_status_;
    double last_max_coefficient_;
    double last_condition_proxy_;

    static std::shared_ptr<Entry> Snapshot(System *sys);
    static double InnerProduct(const Entry& a,const Entry& b);
};

#endif
