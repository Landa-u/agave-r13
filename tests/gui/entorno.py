"""Aisla las pruebas GUI de la config del usuario: importarlo basta; los hijos heredan el entorno."""
import atexit,os,shutil,tempfile
cfg=tempfile.mkdtemp(prefix='agave-cfg-'); atexit.register(shutil.rmtree,cfg,True)
os.environ.update(XDG_CONFIG_HOME=cfg,AGAVE_LANG='en',AGAVE_THEME='dark')
