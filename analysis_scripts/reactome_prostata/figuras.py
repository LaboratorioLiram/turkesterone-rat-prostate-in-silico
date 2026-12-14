# -*- coding: utf-8 -*-
"""Figuras da analise de Reactome da turkesterona (rato) com foco na prostata. Pasta propria: nao altera nenhuma figura ja entregue.
Fig R1: vias significativas (Top 25) x genes, com a cor do gene = associacao com cancer de prostata (Open Targets).
Fig R2: (A) painel de vias de androgenio/esteroides em Top 25 e Top 50; (B) genes ligados a prostata entre os alvos previstos; (C) o sinal sem o AR e sem os outros receptores."""
import os
HERE = os.path.dirname(os.path.abspath(__file__))
import os, sys
sys.path.insert(0, os.path.join(HERE, "..", "figuras"))
import acommon
from acommon import *
import pandas as pd

ROOT = os.path.join(BASE, "Reactome_turkesterona_prostata")
TAB = os.path.join(ROOT, "Tabelas"); acommon.OUT = os.path.join(ROOT, "Figuras"); os.makedirs(acommon.OUT, exist_ok=True)
DOCKED = {"AR", "CYP17A1", "CYP19A1", "ESR1", "ESR2", "HSD11B1", "NR3C1", "NR3C2", "PGR", "PPARG", "SHBG"}
def is_docked(g): return g.upper() in DOCKED
def pc(v): return CMAP(0.04 + 0.92 * float(np.clip(v, 0, 1)))
SHORT = {"HSP90 chaperone cycle for steroid hormone receptors (SHR) in the presence of ligand": "HSP90 chaperone cycle, steroid hormone receptors",
         "Glutamate binding, activation of AMPA receptors and synaptic plasticity": "AMPA receptor activation and synaptic plasticity",
         "SUMO E3 ligases SUMOylate target proteins": "SUMO E3 ligases SUMOylate target proteins",
         "Nuclear Receptor transcription pathway": "Nuclear Receptor transcription pathway"}
GSHORT = {"Gene expression (Transcription)": "Gene expression", "Cellular responses to stimuli": "Cellular responses", "Metabolism of proteins": "Metabolism of proteins",
          "Metabolism": "Metabolism", "Signal Transduction": "Signal transduction", "Neuronal System": "Neuronal system"}

# =========================================================================== R1
def fig1():
    a = pd.read_csv(os.path.join(TAB, "reactome_rato_TUR_Top25_todas_as_vias.csv")); s = a[a.significant].copy()
    gmin = s.groupby("top_level").fdr.min().sort_values(); rank = {g: i for i, g in enumerate(gmin.index)}
    s["gr"] = s.top_level.map(rank); s = s.sort_values(["gr", "fdr"]).reset_index(drop=True); n = len(s)
    mat = pd.read_csv(os.path.join(TAB, "matriz_genes_x_vias_Top25.csv"), index_col=0); genes = list(mat.index); ng = len(genes)
    ROW, Y0 = 0.245, 1.05; CW = 0.143
    H = Y0 + n * ROW + 0.95
    fig = newfig(H)
    letter(fig, 0.02, 0.0, "A")
    ftext(fig, 0.3, 0.05, wrap("Significant Reactome pathways for the rat targets of turkesterone (top 25) and the genes that drive them", 78), fontsize=FT, fontweight="bold", linespacing=0.95)
    axb = axin(fig, 0, Y0, W, n * ROW); axb.set_xlim(0, W); axb.set_ylim(n, 0); bare(axb)
    prev = None; bands = {}
    for i, r in s.iterrows(): bands.setdefault(r.gr, []).append(i)
    for k, (g_, idx) in enumerate(bands.items()):
        if k % 2 == 0: axb.add_patch(Rectangle((0, idx[0]), W, len(idx), fc="#f3f3f3", ec="none", zorder=0))
        axb.text(0.02, idx[0] + 0.5, wrap(GSHORT.get(s.top_level[idx[0]], s.top_level[idx[0]]), 13), fontsize=F2 - 0.3, color="#6a6a6a", fontweight="bold", va="center", linespacing=0.95)
    LX = 2.92
    for i, r in s.iterrows():
        axb.text(LX, i + 0.5, wrap(SHORT.get(r.pathway, r.pathway), 40), ha="right", va="center", fontsize=F2 - 0.3, linespacing=0.9, color=INK)
    # dot plot
    axd = axin(fig, 3.02, Y0, 0.95, n * ROW); axd.set_ylim(n, 0); axd.set_xlim(0, 5.4)
    axd.axvline(-np.log10(0.05), color="#222", ls=":", lw=0.9, zorder=1)
    for x in (0, 2, 4): axd.axvline(x, color=GRID, lw=0.6, zorder=0)
    for i, r in s.iterrows():
        axd.scatter([-np.log10(r.fdr)], [i + 0.5], s=34 + 18 * r.found, color="#2f6aa3", edgecolor="#1b3f63", lw=0.6, zorder=3)
        axd.text(-np.log10(r.fdr), i + 0.5, str(int(r.found)), color="white", fontsize=F2 - 1.2, fontweight="bold", ha="center", va="center", zorder=4)
    axd.set_yticks([]); axd.set_xticks([0, 2, 4]); axd.tick_params(axis="x", labelsize=F2 - 0.4, pad=1.5)
    axd.set_xlabel("−log10 FDR\n(number in dot = genes)", fontsize=F2 - 0.6, labelpad=2, linespacing=0.95)
    for sp_ in ("top", "right", "left"): axd.spines[sp_].set_visible(False)
    # matriz gene x via
    axm = axin(fig, 4.05, Y0, ng * CW, n * ROW); axm.set_xlim(0, ng); axm.set_ylim(n, 0); bare(axm)
    for j, g in enumerate(genes):
        for i, r in s.iterrows():
            if int(mat.loc[g, r.pathway]) == 1:
                axm.add_patch(Rectangle((j + 0.08, i + 0.12), 0.84, 0.76, fc=pc(mat.loc[g, "OT_PCa"]), ec="#1b3f63", lw=0.5, zorder=3))
            else:
                axm.scatter([j + 0.5], [i + 0.5], s=2.0, color="#cfcfcf", zorder=2)
        axm.text(j + 0.55, -0.2, g, rotation=62, ha="left", va="bottom", fontsize=F2 - 0.5, fontweight="bold" if is_docked(g) else "normal", clip_on=False)
    # chave de cor
    yk = Y0 + n * ROW + 0.42
    axk = axin(fig, 4.12, yk, 1.1, 0.09); axk.imshow(np.linspace(0, 1, 100)[None, :], aspect="auto", cmap=CMAP, vmin=-0.04, vmax=1.04); axk.set_xticks([0, 99]); axk.set_xticklabels(["0", "1"], fontsize=F2 - 0.4); axk.set_yticks([])
    for sp_ in axk.spines.values(): sp_.set_linewidth(0.4)
    ftext(fig, 4.12, yk + 0.3, wrap("Cell colour = Open Targets association of the gene with prostate carcinoma; bold = docked target", 46), fontsize=F2 - 0.7, color=INK2, linespacing=0.95)
    ftext(fig, 0.05, yk - 0.02, wrap("Grey dot = gene not in the pathway. Reactome Analysis Service, rat, no interactors, no projection to human; FDR ≤ 0.05 (dotted line). Pathways grouped by their top-level Reactome category.", 70), fontsize=F2 - 0.7, color=INK2, linespacing=0.95)
    save(fig, "ReactomeR1_vias_x_genes_prostata")

# =========================================================================== R2
def fig2():
    pan = pd.read_csv(os.path.join(TAB, "painel_vias_androgenio_prostata.csv"))
    enr = pd.read_csv(os.path.join(TAB, "enriquecimento_genes_prostata.csv"))
    rob = pd.read_csv(os.path.join(TAB, "robustez_sem_receptores.csv"))
    nr = len(pan); ROW = 0.235; Y0 = 0.62
    HA = Y0 + nr * ROW + 0.5
    HB = 3.45
    H = HA + HB
    fig = newfig(H)
    letter(fig, 0.02, 0.0, "A")
    ftext(fig, 0.3, 0.05, "Androgen- and steroid-related Reactome pathways hit by the predicted targets", fontsize=FT, fontweight="bold")
    X1, X2 = 2.68, 3.24; CD = 0.215
    ftext(fig, X1, Y0 - 0.17, "Top 25", fontsize=F2, fontweight="bold", ha="center", color=INK2); ftext(fig, X2, Y0 - 0.17, "Top 50", fontsize=F2, fontweight="bold", ha="center", color=INK2)
    ftext(fig, 3.62, Y0 - 0.17, "Genes hit (top 50)", fontsize=F2, fontweight="bold", color=INK2)
    axa = axin(fig, 0, Y0, W, nr * ROW); axa.set_xlim(0, W); axa.set_ylim(nr, 0); bare(axa)
    for i, r in pan.iterrows():
        if i % 2 == 0: axa.add_patch(Rectangle((0, i), W, 1, fc="#f3f3f3", ec="none", zorder=0))
        axa.text(2.36, i + 0.5, r.via, ha="right", va="center", fontsize=F2 - 0.1)
        for xk, K in ((X1, 25), (X2, 50)):
            f, t, q = r[f"found_{K}"], r[f"total_{K}"], r[f"fdr_{K}"]
            if f == 0:
                axa.text(xk, i + 0.5, "–", ha="center", va="center", fontsize=F, color="#8a8a8a"); continue
            sigf = q <= 0.05
            fc = pc(min(-np.log10(q), 6) / 6) if sigf else "white"
            axa.add_patch(Rectangle((xk - 0.25, i + 0.1), 0.5, 0.8, fc=fc, ec="#1b3f63" if sigf else "#9a9a9a", lw=0.6, zorder=3))
            lum = 0.299 * fc[0] + 0.587 * fc[1] + 0.114 * fc[2] if sigf else 1
            axa.text(xk, i + 0.5, f"{int(f)}/{int(t)}", ha="center", va="center", fontsize=F2 - 0.8, color="white" if lum < 0.5 else INK, zorder=4)
        g = str(r.genes_50) if isinstance(r.genes_50, str) else ""
        g = g.replace(";", ", "); g = g if len(g) <= 46 else g[:g.rfind(",", 0, 44)] + ", …"
        axa.text(3.62, i + 0.5, g, ha="left", va="center", fontsize=F2 - 1.0, color=INK2)
    ftext(fig, 0.05, Y0 + nr * ROW + 0.07, wrap("Box = genes found / genes in the pathway. Filled = FDR ≤ 0.05 (darker = smaller FDR); open = hit but not significant; – = no hit. 'Androgen biosynthesis' only appears when the top 50 are used (Cyp17a1, Hsd17b3 and Srd5a1 rank 33rd, 36th and 42nd).", 120), fontsize=F2 - 0.7, color=INK2, linespacing=0.95)
    # B enriquecimento
    y1 = HA + 0.05
    letter(fig, 0.02, y1, "B"); ftext(fig, 0.3, y1 + 0.05, wrap("Prostate-associated genes among the predictions", 34), fontsize=FT, fontweight="bold", linespacing=0.95)
    axb = axin(fig, 0.62, y1 + 0.62, 2.35, 1.5); axb.set_ylim(0, 0.22); axb.set_xlim(-0.6, 5.5)
    cols = [TUR, "#9a9a9a", "#d6d6d6"]; labs = ["Top 25", "Ranks 26–60", "Proteome"]
    pos = 0
    for gi, (_, e) in enumerate(enr.iterrows()):
        vals = [e.fracao_top25, e.fracao_26_60, e.fracao_proteoma]
        for k, v in enumerate(vals):
            axb.bar(pos + k * 0.85, v, width=0.78, color=cols[k], edgecolor="black", lw=0.5, zorder=3)
            axb.text(pos + k * 0.85, v + 0.004, f"{100 * v:.0f}%" if v >= 0.045 else f"{100 * v:.1f}%".replace(".", "."), ha="center", fontsize=F2 - 0.5)
        axb.text(pos + 0.85, -0.075 - 0.0, "", ha="center")
        pos += 3.2
    axb.set_xticks([0, 0.85, 1.7, 3.2, 4.05, 4.9]); axb.set_xticklabels(["Top\n25", "Ranks\n26–60", "Pro-\nteome"] * 2, fontsize=F2 - 0.8, linespacing=0.9)
    axb.set_ylabel("Fraction of genes", fontsize=F2); axb.yaxis.grid(True, color=GRID, lw=0.6, zorder=0)
    for sp_ in ("top", "right"): axb.spines[sp_].set_visible(False)
    axb.text(0.85, 0.215, "Prostate carcinoma\n(OT ≥ 0.30)", ha="center", va="top", fontsize=F2 - 0.4, fontweight="bold", linespacing=0.95)
    axb.text(4.05, 0.215, "Benign hyperplasia\n(OT ≥ 0.10)", ha="center", va="top", fontsize=F2 - 0.4, fontweight="bold", linespacing=0.95)
    e0, e1 = enr.iloc[0], enr.iloc[1]
    ftext(fig, 0.05, y1 + 0.62 + 1.5 + 0.66, wrap(f"Top 25 vs proteome: p = {e0.p_hipergeometrico_proteoma:.3f} (carcinoma), {e1.p_hipergeometrico_proteoma:.3f} (hyperplasia). Top 25 vs ranks 26–60: p = {e0.p_fisher_top25_vs_26_60:.2f} and {e1.p_fisher_top25_vs_26_60:.2f}.", 62), fontsize=F2 - 0.7, color=INK2, linespacing=0.95)
    # C robustez
    letter(fig, 3.2, y1, "C"); ftext(fig, 3.5, y1 + 0.05, wrap("Nuclear-receptor signal after removing receptors", 34), fontsize=FT, fontweight="bold", linespacing=0.95)
    axc = axin(fig, 4.3, y1 + 0.62, 1.8, 1.5); nrr = len(rob); axc.set_ylim(nrr - 0.4, -0.6); axc.set_xlim(0, 5.6)
    names = ["All 25 targets", "− Ar", "− Ar, Pgr", "− Ar, Pgr, Nr3c1, Nr3c2", "− the four and Nr4a2"]
    for i, r in rob.iterrows():
        v = 0 if pd.isna(r.NR_fdr) else -np.log10(r.NR_fdr); sig = (not pd.isna(r.NR_fdr)) and r.NR_fdr <= 0.05
        axc.barh(i, v, color="#2f6aa3" if sig else "#c9c9c9", edgecolor="black", lw=0.5, height=0.7, zorder=3)
        axc.text(v + 0.08, i, f"{int(r.NR_encontrados)} gene" + ("" if int(r.NR_encontrados) == 1 else "s"), fontsize=F2 - 0.6, va="center")
    axc.axvline(-np.log10(0.05), color="#222", ls=":", lw=0.9, zorder=2)
    axc.set_yticks(range(nrr)); axc.set_yticklabels([wrap(n_, 16) for n_ in names], fontsize=F2 - 0.7, linespacing=0.9); axc.tick_params(axis="y", length=0)
    axc.set_xticks([0, 2, 4]); axc.set_xlabel("−log10 FDR, Nuclear Receptor\ntranscription pathway", fontsize=F2 - 0.4, linespacing=0.95)
    axc.xaxis.grid(True, color=GRID, lw=0.6, zorder=0)
    for sp_ in ("top", "right"): axc.spines[sp_].set_visible(False)
    ftext(fig, 3.5, y1 + 0.62 + 1.5 + 0.66, wrap("Grey = not significant. The signal is carried by the steroid receptors as a family, not by Ar alone.", 52), fontsize=F2 - 0.7, color=INK2, linespacing=0.95)
    save(fig, "ReactomeR2_painel_androgenio_e_enriquecimento")

if __name__ == "__main__":
    fig1(); fig2(); print("ok")
