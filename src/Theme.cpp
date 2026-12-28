/*
This file is part of Agave software.
*/
#include <Theme.h>
#include <cstring>

namespace {
struct Token { const char* name; const char* dark; const char* light; };
const Token tokens[]={
  {"bg","#0B0E14","#f6e7da"},
  {"card","#12161F","#fdf1e6"},
  {"panel","#181D29","#fff7ef"},
  {"raised","#1F2533","#fffaf4"},
  {"surf1","#141925","#f9ece0"},
  {"surf2","#131721","#f7e9db"},
  {"surf3","#121620","#f5e4d5"},
  {"surf4","#0F131B","#f1dcca"},
  {"surf5","#0E1118","#efd8c5"},
  {"surf6","#0D1018","#edd5c1"},
  {"surf7","#111522","#f6e8da"},
  {"surf8","#121722","#f4e5d6"},
  {"surf9","#151A25","#f8eadc"},
  {"surf10","#151A24","#f8eadc"},
  {"surf11","#1A2030","#f3e2d2"},
  {"surf12","#1C2230","#f1dfce"},
  {"ink","#D6DAE3","#3b2a25"},
  {"ink_hi","#FFFFFF","#2a1d19"},
  {"ink_strong","#E6EAF2","#2f211c"},
  {"ink2","#AEB6C6","#5a4036"},
  {"ink2b","#A9B3C5","#5f463b"},
  {"text","#8A93A6","#6b5448"},
  {"muted","#5D6578","#765f50"},
  {"faint","#4D5466","#957d6d"},
  {"accent","#4FC3F7","#ad4413"},
  {"accent_hi","#6DD0FA","#bd4f18"},
  {"accent2","#4FB8EA","#b5481a"},
  {"accent3","#38A9E0","#a63f14"},
  {"accent4","#2E95C9","#8f3711"},
  {"accent5","#2F86B8","#7a2f0e"},
  {"on_accent","#06131A","#fffaf4"},
  {"proton","#E0569B","#b0306f"},
  {"sp_e","#4FC3F7","#1565c0"},   // species tabs
  {"sp_p","#3DDC97","#1b7348"},
  {"sp_h","#F06BB0","#c2185b"},
  {"sp_pr","#FF5C5C","#c0202f"},
  {"proton_ink","#F3C1DA","#8a2b5c"},
  {"ep","#B388FF","#6d44c9"},
  {"amber","#F5A524","#855307"},
  {"amber2","#FFB74D","#8f5a08"},
  {"green","#3DDC97","#1b7348"},
  {"red","#FF5C5C","#c0202f"},
  {"alpha","#2E9E5B","#24804f"},
  {"beta","#8454D6","#6a3fc4"},
  {"ov","255,255,255","59,42,37"},
  {"ov_accent","79,195,247","194,80,28"},
  {"ov_green","61,220,151","47,158,107"},
  {"ov_red","255,92,92","214,40,57"},
  {"ov_shadow","5,7,11","90,64,54"},
  {"ov_proton","224,86,155","196,61,130"},
  {"ov_amber","245,165,36","185,119,14"},
  {"ov_card","18,22,32","253,241,230"},
};
bool light_theme=false;
}

namespace Theme {

QString Sheet(const QString& templ,bool light)
{
  QString s=templ;
  for (const Token& t:tokens) s.replace(QString("@")+t.name+"@",QString::fromLatin1(light?t.light:t.dark));
  return s;
}

QColor Color(const char* token,bool light)
{
  for (const Token& t:tokens) if (!strcmp(t.name,token)) return QColor(QString::fromLatin1(light?t.light:t.dark));
  return QColor();
}

bool Light() { return light_theme; }
void SetLight(bool on) { light_theme=on; }
}
