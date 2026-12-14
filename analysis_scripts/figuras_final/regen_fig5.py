import sys, os, shutil
sys.stdout.reconfigure(encoding="utf-8")
sys.path.insert(0, r"C:\Users\Olympo\Desktop\Ana\codigo\figuras")
import acommon
tmp = r"C:\Users\Olympo\AppData\Local\Temp\claude\s\050986121250\scratchpad\fig5"
os.makedirs(tmp, exist_ok=True); acommon.OUT = tmp
sys.path.insert(0, r"C:\Users\Olympo\Desktop\Ana\codigo\figuras_final")
import figs_novas
figs_novas.OUT = tmp
figs_novas.fig5_validacao()
dst = r"C:\Users\Olympo\Desktop\Ana\Entrega_final_turkesterona_rato_prostata\Figuras\Fig5 validacao redocking e bolso.tif"
shutil.copy(os.path.join(tmp, "Fig5_validacao_redocking_e_bolso.tiff"), dst); print("ok", os.path.getsize(dst))
