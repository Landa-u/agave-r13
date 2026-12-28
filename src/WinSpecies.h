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
#if not defined(BATCH)

#ifndef AGV_WINSPECIES_H
#define AGV_WINSPECIES_H

#include <QtGui>

#include <Parameter.h>
//Qt5 port
#include <QtWidgets/QToolButton>
#include <QComboBox>
#include <QLabel>
#include <QDoubleSpinBox>
#include <QGridLayout>
#include <QCheckBox>
#include <QTableWidget>
#include <QPushButton>
#include <QShowEvent>
#include <QStringList>

class QComboBox;
class QCheckBox;
class QToolButton;
class QDoubleSpinBox;

class QM;

class WinSpecies : public QWidget 
{
  Q_OBJECT

  public:

    WinSpecies(QM*,int);

    QM *qm;

    // Occupation editors.
    QDoubleSpinBox *AlphaBox(void) const { return alphaSpin; }
    QDoubleSpinBox *BetaBox(void) const { return betaSpin; }

  public slots:
 
    void SyncFromSystem(void);   // boxes and HYDROGEN model from the live state
    void SyncMultiplet(void);   // the 2S+1 the two spin boxes make
    void ChangeAlpha(double);
    void ChangeBeta(double);
    void Default(void);
    void ChangeBasis( const QString & );
    void CommitBasisText(void);
    void ShowBasis(void);   // the basis the session holds, e.g. after opening an input
    //void ChangePPs( const QString & );
    void ChangeGuess( const QString & );
    void RefreshHydrogenCenters(void);
    void SelectAllHydrogens(void);
    void ClearHydrogenSelection(void);
    void ApplyHydrogenSelection(void);
    void ChangeHydrogenWavefunction(int);

  protected:

    int type;

    QComboBox *guessBox;
    QComboBox *basisBox;
    QStringList availableBasisNames;
    QComboBox *multipletBox;
    //QComboBox *ppBox;


    QToolButton *contButton;
    /*
    QToolButton *setButton;
    QToolButton *stepButton;
    */

    QDoubleSpinBox *alphaSpin;
    QDoubleSpinBox *betaSpin;
    QTableWidget *hydrogenTable;
    QComboBox *hydrogenWavefunctionBox;
    QLabel *hydrogenParticleLabel;
    QPushButton *selectAllHydrogensButton;
    QPushButton *clearHydrogensButton;

    void showEvent(QShowEvent*);

    /*
    QCheckBox* dirbox;
    QCheckBox* projbox;
    QCheckBox* resbox;
    */
};

#endif // AGV_WINSPECIES_H

#endif
