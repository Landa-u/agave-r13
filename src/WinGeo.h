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

#ifndef AGV_WINGEO_H
#define AGV_WINGEO_H

#include <vector>
#include <Atom.h>
#include <GeometryConstraints.h>
#include <map>
#include <string>

#include <QtGui>
#include <QStringList>

#include <Parameter.h>
//Qt5 port
#include <QTableWidgetItem>

#define Cartesians 0
#define ZMatrix    1

#include <Parameter.h>

using namespace std;

class Agave;
class QGridLayout;
class QCheckBox;
class QToolButton;
class QAction;
class QShowEvent;
class QHideEvent;
class QComboBox;
class QLineEdit;
class QLabel;
class Structure;

class WinGeo : public QWidget
{
  Q_OBJECT

  public:
    WinGeo( Agave* );

    Agave *agv;
    Structure *mol;
    int default_element=6;
    bool use_default;
    char gname[MAXSTR];

    void PlaceAtom(double,double,double,int);
    void SelectAtom(int);
    void CancelSelection();
    void GeometryChanged();
    void RememberGeometry();
    void UndoGeometry();
    void Say(const QString&);   // status line of GEOMETRY
    void FixSelection();        // selected atoms (2, 3, 4) as a fixed coordinate
    void ShowSelection();   // table rows = atoms selected in the viewer
    void RefreshAxes();     // list of fixed / scanned coordinates
    void RemoveAxis(int);
    void ScanSelection();       // same atoms, into the relaxed scan dialog
    void RedoGeometry();
    void ShowPalette(bool on) { if (paletteBoxW) paletteBoxW->setVisible(on); }
    bool PaletteVisible() const { return paletteBoxW && !paletteBoxW->isHidden(); }
    void RefreshPalette();
    // Classical / electronic basis / PROTON / HYDROGEN highlight on the palette.
    void RefreshMarkers();
    bool EditingEnabled() const { return editing_active; }
    void Enabled( bool );
    void AddAtom( int, int, int );
    /*
    void AddGroup(int,int,int);
    void Read(char*,char*);
    */

  public slots:

    void AddAtomStart( void );
    //void AddGroupStart(const QString &);
    void DeleteAtom( void );
    void ExportBatchInput(void);
    std::string InputText(const std::string& geometryLeaf,const std::string& job);
    void Edited(QTableWidgetItem*);
    void SetupMeasurement(const QString &);
    void BuildGroup( const QString & );    
    void ChangeCoordinates( void );
    bool ZMatrixMode(void) const { return CCSET==ZMatrix; }
    void ChangeUnits( void );
    void Update( void );
    //void FitDistance( void );
    /*
    void UseDefault( void );
    void GoRIS(int);
    void BuildTube(int);
    */
    int SGDrv(int*);

  protected:

    void showEvent(QShowEvent*) override;
    void changeEvent(QEvent*) override;
    void hideEvent(QHideEvent*) override;

    // geometry and whatever names its atoms by number, saved together
    struct Snapshot {
      std::vector<Atom> atoms; std::vector<ScanAxis> axes; std::map<std::string,std::string> keys;
      std::string quantum,origin; QString freqFix;
    };
    std::vector<Snapshot> undoGeometry,redoGeometry;
    Snapshot Take();
    void Restore(const Snapshot&);
    bool Busy();   // a task reads the molecule: no edits
    QStringList RenumberAtomKeys(const std::vector<int>& index);   // old -> new, -1 gone
    QWidget *paletteBoxW=0;
    std::vector<QToolButton*> elementButtons;   // index z-1, Z=1..118
    QComboBox *markerMode;
    QLineEdit *elementSearch;
    QLabel *geoStatus=nullptr;
    QWidget *axesBox=nullptr;
    bool ctrlClick=false;   // modifier of the last click on the table
    bool eventFilter(QObject*,QEvent*) override;
    QLabel *elementCard,*markerStatus;
    QString coverageBasis;                      // cache key of basisCoverage
    std::vector<bool> basisCoverage;
    void ShowElementCard(int z);
    void MovePaletteFocus(int z,int dc,int dr);
    QWidget *palette;
    QGridLayout *paletteLayout;
    QToolButton *drawMode=nullptr,*zmatButton=nullptr;
    QAction *undoAction;
    bool editing_active;
    bool bohr;
    char group[MAXSTR];
    int CCSET;
    QTableWidget *tw;
    QStringList *Headers;
};

#endif // AGV_WINGEO_H

#endif
