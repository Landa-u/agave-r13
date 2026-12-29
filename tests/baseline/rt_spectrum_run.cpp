// corre el Spectrum de la GUI (src/GuiRtResults.h, sin tocarlo) sobre una serie de dipolo dada
// uso: rt_spectrum_run <serie> <dt as> <E0x> <E0y> <E0z> <gamma Eh>; serie: t_as dmu_x dmu_y dmu_z
// salida: S <eV> <valor> por punto de la curva y despues el texto de picos
#include <GuiRtResults.h>
#include <QApplication>
#include <cstdio>
#include <cstdlib>

int main(int argc,char** argv)
{
  QApplication app(argc,argv);
  if (argc<7) return 2;
  RtResults r(0);
  const double kick[3]={atof(argv[3]),atof(argv[4]),atof(argv[5])};
  r.SetDamping(atof(argv[6]));
  r.Reset(0.0,0.0,atof(argv[2]),kick,"test");
  std::vector<RtResults::Step> rows;
  FILE* f=fopen(argv[1],"r");
  if (!f) return 2;
  RtResults::Step s={};
  while (fscanf(f,"%lf %lf %lf %lf",&s.t,&s.dmu[0],&s.dmu[1],&s.dmu[2])==4) rows.push_back(s);
  fclose(f);
  // Add redibuja en cada paso: el espectro final solo depende de la serie completa
  r.SetDamping(atof(argv[6]));
  for (const auto& q:rows) r.Add(q,int(rows.size()));
  RtChart *c=static_cast<RtChart*>(r.findChild<QWidget*>("RtSpectrum"));
  for (const auto& series:c->series)
    for (size_t i=0;i<series.x.size();i++) printf("S %.10g %.14e\n",series.x[i],series.y[i]);
  printf("%s\n",r.findChild<QLabel*>("RtPeaks")->text().toUtf8().constData());
  return 0;
}
