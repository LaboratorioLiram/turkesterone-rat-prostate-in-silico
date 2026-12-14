# -*- coding: utf-8 -*-
"""Entrega final: analise-base (rato, turkesterona, prostata) + Reactome novo integrado. Pasta nova; nao altera as entregas anteriores.
Fig1 (A alvos, B rede; o painel C de Reactome antigo saiu) | Fig2 (A top10, B prob x prostata, C enriquecimento de genes de prostata)
Fig3 Reactome vias x genes | Fig4 Reactome androgenio/esteroides + robustez + posicao dos genes do eixo | Fig5 docking, Fig6 poses, Fig7 dinamica (copiadas; dinamica e docking renumeradas)."""
import os
HERE = os.path.dirname(os.path.abspath(__file__))
import os, sys, shutil, glob
sys.stdout.reconfigure(encoding="utf-8")
BASE = os.environ.get("PROJECT_ROOT", os.getcwd())
FINAL = os.path.join(BASE, "Entrega_final_turkesterona_rato_prostata"); FF = os.path.join(FINAL, "Figuras"); os.makedirs(FF, exist_ok=True)
OLDF = os.path.join(BASE, "Entrega_turquesterona_rato_prostata", "Figuras")
sys.path.insert(0, os.path.join(BASE, "codigo", "figuras")); sys.path.insert(0, os.path.join(BASE, "codigo", "figuras_final"))

# ---- 1) Reactome (novo): executa o script de figuras com saida redirecionada
rs = open(os.path.join(BASE, "codigo", "reactome_prostata", "figuras.py"), encoding="utf-8").read()
rs = rs.replace('acommon.OUT = os.path.join(ROOT, "Figuras"); os.makedirs(acommon.OUT, exist_ok=True)', f'acommon.OUT = r"{FF}"')
rs = rs.replace("ReactomeR1_vias_x_genes_prostata", "Fig3_reactome_vias_x_genes_prostata")
rs = rs.replace('    letter(fig, 0.02, 0.0, "A")\n    ftext(fig, 0.3, 0.05, wrap("Significant Reactome', '    ftext(fig, 0.05, 0.05, wrap("Significant Reactome')
rs = rs.replace("bare(axm)", "bare(axm); axm.patch.set_alpha(0)").replace("axd.set_xlim(0, 5.4)", "axd.set_xlim(0, 5.4); axd.patch.set_alpha(0)")
rs = rs[:rs.index("# =========================================================================== R2")]
ns = {"__name__": "reactome_mod"}; exec(compile(rs, "reactome_figuras", "exec"), ns)
ns["fig1"]()
from acommon import *
import acommon, pandas as pd
acommon.OUT = FF
TAB = ns["TAB"]; pc = ns["pc"]; is_docked = ns["is_docked"]
stp = pd.read_csv(os.path.join(BASE, "02_STP", "STP_TUR_Rattus_norvegicus.tsv"), sep="\t").sort_values("rank").reset_index(drop=True)

def bars_enrichment(fig, x0, y0, enr):
    axb = axin(fig, x0 + 0.62, y0 + 0.62, 2.35, 1.4); axb.set_ylim(0, 0.22); axb.set_xlim(-0.6, 5.5)
    cols = [TUR, "#9a9a9a", "#d6d6d6"]; pos = 0
    for _, e in enr.iterrows():
        for k, v in enumerate([e.fracao_top25, e.fracao_26_60, e.fracao_proteoma]):
            axb.bar(pos + k * 0.85, v, width=0.78, color=cols[k], edgecolor="black", lw=0.5, zorder=3)
            axb.text(pos + k * 0.85, v + 0.004, f"{100 * v:.0f}%" if v >= 0.045 else f"{100 * v:.1f}%", ha="center", fontsize=F2 - 0.5)
        pos += 3.2
    axb.set_xticks([0, 0.85, 1.7, 3.2, 4.05, 4.9]); axb.set_xticklabels(["Top\n25", "Ranks\n26–60", "Pro-\nteome"] * 2, fontsize=F2 - 0.8, linespacing=0.9)
    axb.set_ylabel("Fraction of genes", fontsize=F2); axb.yaxis.grid(True, color=GRID, lw=0.6, zorder=0)
    for sp_ in ("top", "right"): axb.spines[sp_].set_visible(False)
    axb.text(0.85, 0.215, "Prostate carcinoma\n(Open Targets ≥ 0.30)", ha="center", va="top", fontsize=F2 - 0.9, fontweight="bold", linespacing=0.95)
    axb.text(4.05, 0.215, "Benign hyperplasia\n(Open Targets ≥ 0.10)", ha="center", va="top", fontsize=F2 - 0.9, fontweight="bold", linespacing=0.95)

def fig2_extra(fig, y0):
    enr = pd.read_csv(os.path.join(TAB, "enriquecimento_genes_prostata.csv")); e0, e1 = enr.iloc[0], enr.iloc[1]
    letter(fig, 0.02, y0, "C"); ftext(fig, 0.3, y0 + 0.05, wrap("Prostate-associated genes among the predicted targets", 60), fontsize=FT, fontweight="bold")
    bars_enrichment(fig, 0.0, y0, enr)
    t = (f"Open Targets association with prostate carcinoma ≥ 0.30 ({int(e0.acertos_top25)} of 25 top targets: {', '.join(e0.genes_top25.split(';'))}) "
         f"and with benign hyperplasia ≥ 0.10 ({int(e1.acertos_top25)}: {', '.join(e1.genes_top25.split(';'))}).\n\n"
         f"Top 25 vs proteome (hypergeometric): p = {e0.p_hipergeometrico_proteoma:.3f} and {e1.p_hipergeometrico_proteoma:.3f}.\n"
         f"Top 25 vs ranks 26–60 of the same list (Fisher): p = {e0.p_fisher_top25_vs_26_60:.2f} and {e1.p_fisher_top25_vs_26_60:.2f}, so the enrichment is not specific to the highest-ranked targets.")
    ftext(fig, 3.45, y0 + 0.62, wrap(t, 46), fontsize=F2 - 0.4, color=INK2, linespacing=1.0)

def fig4():
    pan = pd.read_csv(os.path.join(TAB, "painel_vias_androgenio_prostata.csv")); rob = pd.read_csv(os.path.join(TAB, "robustez_sem_receptores.csv"))
    nr = len(pan); ROW = 0.235; Y0 = 0.62; HA = Y0 + nr * ROW + 0.55; HB = 3.35
    fig = newfig(HA + HB)
    letter(fig, 0.02, 0.0, "A"); ftext(fig, 0.3, 0.05, "Androgen- and steroid-related Reactome pathways hit by the predicted targets", fontsize=FT, fontweight="bold")
    X1, X2 = 2.68, 3.24
    ftext(fig, X1, Y0 - 0.17, "Top 25", fontsize=F2, fontweight="bold", ha="center", color=INK2); ftext(fig, X2, Y0 - 0.17, "Top 50", fontsize=F2, fontweight="bold", ha="center", color=INK2)
    ftext(fig, 3.62, Y0 - 0.17, "Genes hit (top 50)", fontsize=F2, fontweight="bold", color=INK2)
    axa = axin(fig, 0, Y0, W, nr * ROW); axa.set_xlim(0, W); axa.set_ylim(nr, 0); bare(axa)
    for i, r in pan.iterrows():
        if i % 2 == 0: axa.add_patch(Rectangle((0, i), W, 1, fc="#f3f3f3", ec="none", zorder=0))
        axa.text(2.36, i + 0.5, r.via, ha="right", va="center", fontsize=F2 - 0.1)
        for xk, K in ((X1, 25), (X2, 50)):
            f, t, q = r[f"found_{K}"], r[f"total_{K}"], r[f"fdr_{K}"]
            if f == 0: axa.text(xk, i + 0.5, "–", ha="center", va="center", fontsize=F, color="#8a8a8a"); continue
            sigf = q <= 0.05; fc = pc(min(-np.log10(q), 6) / 6) if sigf else "white"
            axa.add_patch(Rectangle((xk - 0.25, i + 0.1), 0.5, 0.8, fc=fc, ec="#1b3f63" if sigf else "#9a9a9a", lw=0.6, zorder=3))
            lum = 0.299 * fc[0] + 0.587 * fc[1] + 0.114 * fc[2] if sigf else 1
            axa.text(xk, i + 0.5, f"{int(f)}/{int(t)}", ha="center", va="center", fontsize=F2 - 0.8, color="white" if lum < 0.5 else INK, zorder=4)
        g = str(r.genes_50).replace(";", ", ") if isinstance(r.genes_50, str) else ""; g = g if len(g) <= 46 else g[:g.rfind(",", 0, 44)] + ", …"
        axa.text(3.62, i + 0.5, g, ha="left", va="center", fontsize=F2 - 1.0, color=INK2)
    ftext(fig, 0.05, Y0 + nr * ROW + 0.07, wrap("Box = genes found / genes in the pathway. Filled = FDR ≤ 0.05 (darker = smaller FDR); open = hit but not significant; – = no hit. 'Androgen biosynthesis' only appears with the top 50 (Cyp17a1, Hsd17b3, Srd5a1: ranks 33, 36, 42).", 120), fontsize=F2 - 0.7, color=INK2, linespacing=0.95)
    y1 = HA + 0.05
    letter(fig, 0.02, y1, "B"); ftext(fig, 0.3, y1 + 0.05, wrap("Nuclear-receptor signal after removing receptors", 34), fontsize=FT, fontweight="bold", linespacing=0.95)
    axc = axin(fig, 1.2, y1 + 0.62, 1.7, 1.5); nrr = len(rob); axc.set_ylim(nrr - 0.4, -0.6); axc.set_xlim(0, 5.6)
    names = ["All 25 targets", "− Ar", "− Ar, Pgr", "− Ar, Pgr, Nr3c1, Nr3c2", "− the four and Nr4a2"]
    for i, r in rob.iterrows():
        v = 0 if pd.isna(r.NR_fdr) else -np.log10(r.NR_fdr); sig = (not pd.isna(r.NR_fdr)) and r.NR_fdr <= 0.05
        axc.barh(i, v, color="#2f6aa3" if sig else "#c9c9c9", edgecolor="black", lw=0.5, height=0.7, zorder=3)
        axc.text(v + 0.08, i, f"{int(r.NR_encontrados)} gene" + ("" if int(r.NR_encontrados) == 1 else "s"), fontsize=F2 - 0.6, va="center", bbox=dict(fc="white", ec="none", pad=0.6), zorder=5)
    axc.axvline(-np.log10(0.05), color="#222", ls=":", lw=0.9, zorder=2)
    axc.set_yticks(range(nrr)); axc.set_yticklabels([wrap(n_, 16) for n_ in names], fontsize=F2 - 0.7, linespacing=0.9); axc.tick_params(axis="y", length=0)
    axc.set_xticks([0, 2, 4]); axc.set_xlabel("−log10 FDR, Nuclear Receptor\ntranscription pathway", fontsize=F2 - 0.4, linespacing=0.95)
    axc.xaxis.grid(True, color=GRID, lw=0.6, zorder=0)
    for sp_ in ("top", "right"): axc.spines[sp_].set_visible(False)
    ftext(fig, 0.05, y1 + 0.62 + 1.5 + 0.66, wrap("Grey = not significant. The signal needs the steroid receptors as a family, not Ar alone.", 52), fontsize=F2 - 0.7, color=INK2, linespacing=0.95)
    letter(fig, 3.2, y1, "C"); ftext(fig, 3.5, y1 + 0.05, wrap("Rank of the androgen-axis genes among the rat predictions", 36), fontsize=FT, fontweight="bold", linespacing=0.95)
    axis = ["Ar", "Pgr", "Nr3c2", "Nr3c1", "Shbg", "Cyp19a1", "Cyp17a1", "Hsd17b3", "Srd5a1", "Hsd11b2", "Hsd11b1", "Srd5a2", "Esr1", "Esr2"]
    rk = dict(zip(stp.gene, stp["rank"]))
    ax = axin(fig, 4.3, y1 + 0.62, 1.85, 2.2); n = len(axis); ax.set_ylim(n - 0.4, -0.6); ax.set_xlim(0, 74)
    for k_ in (10, 25, 50): ax.axvline(k_, color="#555", ls=":", lw=0.9, zorder=1); ax.text(k_, -0.75, f"K={k_}", fontsize=F2 - 0.8, ha="center", va="bottom", color=INK2)
    for i, g in enumerate(axis):
        if i % 2 == 0: ax.axhspan(i - 0.5, i + 0.5, color="#f3f3f3", zorder=0)
        if g in rk: ax.scatter(rk[g], i, s=34, color=CLS[cls(g)], edgecolor="black", lw=0.5, zorder=3); ax.text(rk[g] + 2, i, str(int(rk[g])), fontsize=F2 - 0.5, va="center", color=INK2)
        else: ax.scatter(69, i, s=26, facecolor="white", edgecolor="#8a8a8a", lw=0.8, zorder=3)
    ax.set_yticks(range(n)); ax.set_yticklabels(axis, fontsize=F2)
    for lab_, g in zip(ax.get_yticklabels(), axis):
        if is_docked(g): lab_.set_fontweight("bold")
    ax.set_xticks([1, 20, 40, 60]); ax.set_xlabel("Rank in the STP list\n(hollow = not predicted)", fontsize=F2, linespacing=1.0); ax.tick_params(axis="y", length=0)
    for sp_ in ("top", "right", "left"): ax.spines[sp_].set_visible(False)
    save(fig, "Fig4_reactome_androgenio_robustez_eixo")

# ---- 2) Figuras 1 e 2 da analise-base, sem o Reactome antigo e com o painel novo
src = open(os.path.join(BASE, "codigo", "figuras_rato", "gerar_figuras_rato.py"), encoding="utf-8").read()
src = src.replace('DEST = os.path.join(BASE, "Entrega_turquesterona_rato_prostata", "Figuras"); os.makedirs(DEST, exist_ok=True)', f'DEST = r"{FF}"')
a = src.index("    # C Reactome"); b = src.index('    save(fig, "Fig1_alvos_rede_rato")'); src = src[:a] + src[b:]
src = src.replace("    H = 0.62 + TOPB + 0.45 + Hc", "    H = 0.62 + TOPB + 0.45 + 0.4")
KEY = """    axk = axin(fig, 0.9, 5.58, 1.1, 0.07); axk.imshow(np.linspace(0, 1, 100)[None, :], aspect="auto", cmap=CMAP, vmin=-0.04, vmax=1.04); axk.set_xticks([0, 99]); axk.set_xticklabels(["0", "1"], fontsize=F2 - 0.4); axk.set_yticks([]); axk.tick_params(length=2, pad=1.5)
    for sp_ in axk.spines.values(): sp_.set_linewidth(0.4)
    ftext(fig, 0.04, 5.53, "BPH / PCa colour:", fontsize=F2 - 0.4, color=INK2); ftext(fig, 2.08, 5.53, "Open Targets association score", fontsize=F2 - 0.4, color=INK2)
"""
src = src.replace('    save(fig, "Fig1_alvos_rede_rato")', KEY + '    save(fig, "Fig1_alvos_rede_rato")')
src = src.replace("    fig = newfig(3.3)\n    t = top.head(10)", "    fig = newfig(5.85)\n    t = top.head(10)")
src = src.replace("1 - 3.17 / 3.3), 0.09 / W, 0.09 / 3.3,", "1 - 3.17 / 5.85), 0.09 / W, 0.09 / 5.85,")
src = src.replace('    save(fig, "Fig2_top10_e_associacao_prostata")', '    fig2_extra(fig, 3.45)\n    save(fig, "Fig2_top10_e_associacao_prostata")')

src = src.replace('f"Top {n} predicted targets of turkesterone (SwissTargetPrediction, rat)", 34', 'f"Top {n} predicted targets of turkesterone (rat)", 34')
ns2 = {"__name__": "base_mod", "fig2_extra": fig2_extra}; exec(compile(src, "gerar_figuras_rato", "exec"), ns2)
acommon.OUT = FF
ns2["fig1"](); ns2["fig2"](); fig4()

# ---- 3) Figuras redesenhadas (5 validacao, 6 docking, 8 dinamica) e poses (7, copiada)
import figs_novas
acommon.OUT = FF
figs_novas.fig5_validacao(); figs_novas.fig6_docking(); figs_novas.fig8_md()
for ext in ("png", "pdf", "tiff"): shutil.copy(os.path.join(OLDF, f"Fig6_poses_docking_rato.{ext}"), os.path.join(FF, f"Fig7_poses_docking_rato.{ext}"))
print("ok", sorted(os.listdir(FF)))
