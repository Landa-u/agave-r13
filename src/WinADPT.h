/*
This file is part of Agave software.

    Agave is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, version 3 of the License.

Cite as follows:
 
R. Flores-Moreno, Agave 2, Guadalajara Jal. (2026)
*/
#if not defined(BATCH)

#ifndef AGV_WINADPT_H
#define AGV_WINADPT_H

#include <QtGui>
#include <QtWidgets>

class Agave;
class QM;

// ADPT page: linear-response (auxiliary density perturbation theory) descriptors, orbital binding energies and polarizability.
class WinADPT : public QWidget
{
  Q_OBJECT

  public:
    WinADPT( Agave*, QM* );

    Agave *agv;
    QM *qm;

  public slots:
    void ComputeConceptual(void);
    void ComputeOrbital(void);
    void ComputePolarizability(void);

  protected:
    int typea=0,spina=0;
    QComboBox *speciesBox,*spinBox;
    QSpinBox *orbitalBox;
    QLabel *status,*orbitalResult,*alphaResult;
    QCheckBox *deltaBox;
    QTreeWidget *tree;
    QTableWidget *atoms,*species,*alphaTable;
    bool Ready(QString& why);
    QString Refusal() const;
    QString Persist(const QString&,bool);
};

#endif // AGV_WINADPT_H
#endif
