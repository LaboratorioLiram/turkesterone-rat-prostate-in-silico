# -*- coding: utf-8 -*-
"""acommon - estilo das figuras in silico da Ana (artigo so da turquesterona) no padrao ja usado no artigo do sistema nervoso central:
tamanho real da pagina (6,3 in = 16 cm de largura), fontes de 6,8 a 8,6 pt, mapa YlGnBu, letras de painel em negrito, 600 dpi (PNG, PDF e TIFF-LZW).
Moleculas: turquesterona (TUR) + referencias DHT e testosterona + ligante cristalografico. A 20-hidroxiecdisona NAO aparece em nenhuma figura."""
import os
HERE = os.path.dirname(os.path.abspath(__file__))
import os
import numpy as np
import matplotlib as mpl; mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

BASE = os.environ.get("PROJECT_ROOT", os.getcwd())
R3, DK, MDD, SUP = (os.path.join(BASE, d) for d in ("03_Rede_Reactome", "04_Docking", "05_Dinamica_molecular", "08_Material_suplementar"))
OUT = os.path.join(BASE, "07_Figuras"); os.makedirs(OUT, exist_ok=True)

W = 6.3
INK, INK2, GRID = "#111111", "#4d4d4d", "#e3e3e3"
CMAP = plt.get_cmap("YlGnBu")
TUR = "#D55E00"                                           # mesma cor do primeiro composto do artigo do SNC
LIG = {"TUR": "#D55E00", "DHT": "#009E73", "TES": "#6A3D9A", "ref": "#5f5f5f"}
CLS = {"GPCR": "#0072B2", "Ion channel": "#E69F00", "Nuclear receptor": "#CC79A7", "Enzyme": "#009E73", "Transporter": "#56B4E9", "Other": "#9a9a9a"}
F, F2, FT, FL = 7.8, 6.8, 8.6, 12
mpl.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": F, "text.color": INK, "axes.labelcolor": INK,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.edgecolor": "#8a8a8a", "axes.linewidth": 0.6, "xtick.labelsize": F, "ytick.labelsize": F,
                     "xtick.major.size": 2.5, "ytick.major.size": 2.5, "xtick.major.width": 0.6, "ytick.major.width": 0.6, "hatch.linewidth": 0.5})
NL = chr(10)

# classe de proteina (anotacao manual a partir do nome do alvo; nao vem do STP)
_CLASS = {
 "Nuclear receptor": "AR ESR1 ESR2 NR3C1 NR3C2 PGR NR4A2",
 "Enzyme": "HSD11B1 HSD11B2 BACE1 BCHE CYP19A1 CYP17A1 CDC25A HMGCR PTPN1 PTPN2 AKR1B10 FNTA+FNTB SENP1 PDE4D PNLIP CYP51A1 POLB NOS2 FDFT1 CAMK2A PRKCG MGLL",
 "GPCR": "PTGER2 PTGER4 GPR183 CNR1",
 "Ion channel": "TRPM2",
 "Transporter": "SLC6A4 NPC1L1",
}
CLASS_OF = {g: c for c, s in _CLASS.items() for g in s.split()}
def cls(gene): return CLASS_OF.get(gene.upper(), "Other")

def save(fig, name, dpi=600):
    for ext in ("png", "pdf", "tiff"):
        kw = dict(dpi=dpi)
        if ext == "tiff": kw["pil_kwargs"] = {"compression": "tiff_lzw"}
        fig.savefig(os.path.join(OUT, f"{name}.{ext}"), **kw)
    print("salvo", name, fig.get_size_inches(), flush=True); plt.close(fig)
def newfig(h): return plt.figure(figsize=(W, h))
def axin(fig, l, t, w, h):
    H = fig.get_figheight(); return fig.add_axes([l / W, 1 - (t + h) / H, w / W, h / H])
def ftext(fig, x, y, s, **kw):
    H = fig.get_figheight(); kw.setdefault("va", "top"); return fig.text(x / W, 1 - y / H, s, **kw)
def letter(fig, x, y, s): ftext(fig, x, y, s, fontsize=FL, fontweight="bold")
def bare(ax): ax.set_xticks([]); ax.set_yticks([]); [sp.set_visible(False) for sp in ax.spines.values()]
def cell(ax, x, y, fc, w, h, ec="none", lw=0): ax.add_patch(Rectangle((x - w / 2, y - h / 2), w, h, fc=fc, ec=ec, lw=lw, zorder=2))
def dark(c, k=0.78):
    r, g_, b = mpl.colors.to_rgb(c); return (r * k, g_ * k, b * k)
def wrap(s, n):
    out, line = [], ""
    for w_ in s.split():
        if len(line) + len(w_) + 1 > n: out.append(line); line = w_
        else: line = (line + " " + w_).strip()
    out.append(line); return NL.join(out)
