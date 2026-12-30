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
#include <atomic>
#include <memory>
#include <thread>
#include <vector>

class Agave;
class QM;
struct FreqRun;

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
    ~WinFreq();

    Agave *agv;
    QM *qm;

  public slots:
    void Compute(void);
    void Stop(void);
    void SaveImage(void);

  protected:
    // el calculo corre en su hilo; la ventana muestra avance y resultado
    void Finish(void);
    void Lock(bool);
    void Join(void);
    std::thread worker;
    std::atomic<bool> cancel{false};
    bool running=false;
    std::unique_ptr<FreqRun> job;
    QPushButton *goButton,*stopButton,*pngButton;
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
