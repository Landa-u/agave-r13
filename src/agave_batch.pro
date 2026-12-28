TEMPLATE = app
TARGET = agave_batch

CONFIG += console c++11

# Parallel evaluation of visualization fields. Disable with CONFIG+=no_openmp.
!contains(CONFIG, no_openmp) {
    QMAKE_CXXFLAGS += -fopenmp
    QMAKE_LFLAGS += -fopenmp
    LIBS += -fopenmp
    DEFINES += AGAVE_OPENMP
}
CONFIG -= app_bundle qt

DEFINES += BATCH

DEPENDPATH += .
INCLUDEPATH += .

LIBS += -llapacke -llapack -lblas

# Same scientific core as the GUI build.  Only windows, OpenGL viewer,
# plotter and surface widgets are excluded.
SOURCES += \
    ADFT.cpp \
    EPCFunctional.cpp \
    ADPT.cpp \
    Atom.cpp \
    Array.cpp \
    Basis.cpp \
    Becke.cpp \
    Bessel.cpp \
    CFP.cpp \
    CFunctional.cpp \
    Checkpoint.cpp \
    StaticAnalysis.cpp \
    Criteria.cpp \
    ProtonClusters.cpp \
    DeltaSCF.cpp \
    RunArchive.cpp \
    RelaxedScan.cpp \
    ComplexMatrix.cpp \
    DFT.cpp \
    ECP.cpp \
    Element.cpp \
    Evaluator.cpp \
    GAPP.cpp \
    GM.cpp \
    Gradient.cpp \
    Grid.cpp \
    Harmonic.cpp \
    Engine.cpp \
    Hessian.cpp \
    Internals.cpp \
    ModelHessian.cpp \
    PRFO.cpp \
    DHS.cpp \
    MD.cpp \
    NoseHoover.cpp \
    MDAnalysis.cpp \
    DispersionD2.cpp \
    DispersionD3.cpp \
    MDRun.cpp \
    IRC.cpp \
    Integrator.cpp \
    JobManager.cpp \
    InputModel.cpp \
    KD.cpp \
    KDC.cpp \
    LCGM.cpp \
    LCKDC.cpp \
    LCPLCGM.cpp \
    LCSQC.cpp \
    LCSumKDC.cpp \
    Lebedev.cpp \
    LOI.cpp \
    LOLOI.cpp \
    main.cpp \
    Math.cpp \
    Matrix.cpp \
    MPPT.cpp \
    MulticomponentDIIS.cpp \
    NMR.cpp \
    OPT.cpp \
    PBC.cpp \
    PII.cpp \
    Propagator.cpp \
    PropagatorFock.cpp \
    PropagatorLehmann.cpp \
    PropagatorRun.cpp \
    PLCGM.cpp \
    QM.cpp \
    Radial.cpp \
    RTADFT.cpp \
    SCF.cpp \
    SE.cpp \
    Set.cpp \
    Shell.cpp \
    Stability.cpp \
    Species.cpp \
    SpinCSF.cpp \
    SQC.cpp \
    SQEO.cpp \
    SQO.cpp \
    SSQ.cpp \
    Structure.cpp \
    SumKDC.cpp \
    SumSQC.cpp \
    Symmetry.cpp \
    System.cpp \
    Tag.cpp \
    TDDFT.cpp \
    ThermalOccupations.cpp \
    Time.cpp \
    Units.cpp \
    Vector.cpp \
    Thermo.cpp \
    Vibrations.cpp \
    XFunctional.cpp
