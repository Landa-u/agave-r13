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

#ifndef AGV_WINTDDFT_H
#define AGV_WINTDDFT_H

#include <atomic>
#include <memory>
#include <thread>

#include <QWidget>

class QCheckBox;
class QComboBox;
class QLabel;
class QLineEdit;
class QPushButton;
class QSpinBox;
class QTemporaryDir;
class Agave;
class QM;
class GuiSection;
class TdResults;

// pestaña de metodo td-dft: seleccion y umbrales; el calculo corre en su hilo
class WinTDDFT : public QWidget
{
  Q_OBJECT

  public:
    WinTDDFT( Agave*, QM* );
    ~WinTDDFT();

    Agave *agv;
    QM *qm;
    TdResults *results;   // Observatory la pone en Telemetry

  public slots:

    void Compute(void);
    void Stop(void);
    void Save(void);
    void LoadedCheckpoint(void);
    void Sync(void);      // desde la sesion y el estado del scf

  private:

    void Finish(bool certified,const QString& failure);
    void Show(bool certified,const QString& failure);
    QList<QPair<QString,QString> > Reference(bool tda,bool triplet,int roots,long long pairs) const;
    void Lock(bool);
    void Join(void);

    std::thread worker;
    std::atomic<bool> cancel;
    bool running=false,stopped=false,have=false,triplet=false;
    int run=0;            // excited.run de lo que muestra Telemetry
    std::unique_ptr<QTemporaryDir> dir;

    QComboBox *approx,*spin;
    QCheckBox *include;
    QSpinBox *nstates,*maxIter;
    QLineEdit *tolerance,*ortho,*alpha;
    QLabel *ready,*status,*reference;
    QPushButton *startButton,*stopButton,*saveButton;
    GuiSection *sections[3];
};

#endif // AGV_WINTDDFT_H

#endif
