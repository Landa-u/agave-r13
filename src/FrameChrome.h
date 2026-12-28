#if not defined(BATCH)
#ifndef AGV_FRAMECHROME_H
#define AGV_FRAMECHROME_H
// Ventana sin marco del sistema: la barra de menús hace de barra de título con los botones del tema.
// AGAVE_NATIVE_FRAME=1 conserva el marco del sistema.
class QMainWindow;
namespace FrameChrome { void Install(QMainWindow* w); }
#endif
#endif
