#ifndef AGV_CHECKPOINT_H
#define AGV_CHECKPOINT_H

#include <string>
#include <iosfwd>

class QM;

class Checkpoint
{
  public:
    // Visualization checkpoint: stores the converged molecular geometry,
    // species setup, density/orbital/Fock matrices and orbital energies.
    // It is sufficient to reconstruct all present one-particle fields in
    // the GUI.  The v9 format also stores the explicit HF R/U route and MP2
    // postprocessing configuration; no amplitudes are persisted.
    // The v7 format stores proton placement, ghost charges and template identity;
    // v1-v6 load with historical centers/charges. It also embeds the physical term-timing CSV as
    // immutable audit metadata. DIIS history and time-propagation state are
    // intentionally not part of this format.
    static bool Save(QM*,const char*,std::string* error=0);
    static bool Load(QM*,const char*,std::string* error=0);
    static bool CaptureInitial(QM*,std::string* error=0);
    static bool RestoreInitial(QM*,std::string* error=0);
    static bool WriteState(QM*,std::ostream&,bool history,std::string* error=0);
    static bool ReadState(QM*,std::istream&,std::string* error=0);
};

#endif
