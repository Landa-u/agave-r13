/*
This file is part of Agave software.

    Agave is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, version 3 of the License.

Cite as follows:
 
R. Flores-Moreno, Agave 2, Guadalajara Jal. (2026)
*/
#if not defined(BATCH)

#ifndef AGV_WINFREQ_H
#define AGV_WINFREQ_H

#include <QtGui>
#include <QtWidgets>
#include <vector>

class Agave;
class QM;

// espectro ir: curva lorentziana (area = suma de intensidades)
class SpectrumView : public QWidget
{
  Q_OBJECT

  public:
    SpectrumView(QWidget* parent=0);
    void SetModes(const std::vector<double>& w,const std::vector<double>& a);
    void SetFWHM(double f) { fwhm=f; update(); }
    QImage Render(int width,int height,bool light) const;   // fondo blanco

  protected:
    void paintEvent(QPaintEvent*);
    void Paint(QPainter&,const QRect&,bool light,bool paper) const;
    std::vector<double> freq,inten;
    double fwhm=20.0;
};

// pagina de frecuencias: hessiano fd, modos armonicos e ir
class WinFreq : public QWidget
{
  Q_OBJECT

  public:
    WinFreq( Agave*, QM* );

    Agave *agv;
    QM *qm;

  public slots:
    void Compute(void);
    void SaveImage(void);

  protected:
    QDoubleSpinBox *stepBox,*forceBox,*fwhmBox,*tempBox,*presBox,*omegaBox;
    QSpinBox *sigmaBox;
    QTableWidget *thermo;
    QSpinBox *retryBox;
    QLineEdit *fixBox;
    QLabel *status;
    QTableWidget *table;
    SpectrumView *view;
};

#endif // AGV_WINFREQ_H
#endif
