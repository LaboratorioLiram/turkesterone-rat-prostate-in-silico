# -*- coding: utf-8 -*-
"""Figuras 1-5 da versao SO TURKESTERONA, SO RATO, com foco em PROSTATA.
Mesmo padrao visual da entrega anterior (6,3 in, 600 dpi, YlGnBu). Nenhum dado de humano (STP, Reactome, sobreposicao) e desenhado.
Os receptores de docking que so existem como estrutura humana (ou de camundongo) aparecem marcados (H / M); R = estrutura de rato.
Fig1 alvos + rede + Reactome (rato) com associacao prostatica; Fig2 top 10 + alvo x associacao com prostata;
Fig3 sensibilidade ao corte Top K + posicao dos alvos do eixo androgenico no ranking; Fig4 redocking/docking; Fig5 dinamica molecular (AR de rato)."""
import os
HERE = os.path.dirname(os.path.abspath(__file__))
import os, sys, glob
sys.path.insert(0, os.path.join(os.path.join(HERE, "..", "figuras")))
import acommon
from acommon import *
import pandas as pd
from matplotlib.lines import Line2D

DEST = os.path.join(BASE, "Entrega_turquesterona_rato_prostata", "Figuras"); os.makedirs(DEST, exist_ok=True)
acommon.OUT = DEST
SP = "Rattus_norvegicus"
top = pd.read_csv(os.path.join(R3, "top25_targets_annotated.csv")); top = top[(top.compound == "TUR") & (top.species == SP)].sort_values("rank").reset_index(drop=True)
react = pd.read_csv(os.path.join(R3, "Reactome_clusters.csv")); react = react[(react.compound == "TUR") & (react.species == SP)]
edges = pd.read_csv(os.path.join(R3, "STRING_edges_top25.csv")); edges = edges[(edges.compound == "TUR") & (edges.species == SP)]
stp = pd.read_csv(os.path.join(BASE, "02_STP", "STP_TUR_Rattus_norvegicus.tsv"), sep="\t").sort_values("rank").reset_index(drop=True)
DOCKED = {"AR", "CYP17A1", "CYP19A1", "ESR1", "ESR2", "HSD11B1", "NR3C1", "NR3C2", "PGR", "PPARG", "SHBG"}
PMAX = 0.12
def is_docked(g): return g.upper() in DOCKED
def ot_color(v): return CMAP(0.04 + 0.92 * float(np.clip(v, 0, 1)))

def cluster_table():
    rows = []
    for c, g in react.groupby("cluster"):
        best = g.sort_values("fdr").iloc[0]
        genes = sorted({x for s in g["genes_found"] for x in str(s).split(";")})
        rows.append(dict(cluster=int(c), pathway=best.pathway, fdr=best.fdr, genes=genes))
    return pd.DataFrame(rows).sort_values("fdr").reset_index(drop=True)

# =========================================================================== Fig 1
def fig1():
    t = top; n = len(t); ct = cluster_table(); nc = len(ct)
    PITCH, TOPB, CP = 0.168, 4.45, 0.235
    Hc = 0.62 + nc * CP + 0.3
    H = 0.62 + TOPB + 0.45 + Hc
    fig = newfig(H)
    letter(fig, 0.02, 0.0, "A")
    ftext(fig, 0.3, 0.05, wrap(f"Top {n} predicted targets of turkesterone (SwissTargetPrediction, rat)", 34), fontsize=FT, fontweight="bold", linespacing=0.95)
    ax = axin(fig, 0, 0.62, 2.62, n * PITCH); ax.set_xlim(0, 2.62); ax.set_ylim(n, 0); bare(ax)
    X0, XL = 1.0, 0.78; OX1, OX2 = 2.2, 2.42
    ax.plot([X0, X0], [-0.1, n], color="#bdbdbd", lw=0.6, zorder=1)
    for j, (ox, lab_) in enumerate(((OX1, "BPH"), (OX2, "PCa"))):
        ftext(fig, ox, 0.62 - 0.17, lab_, fontsize=F2 - 0.3, fontweight="bold", ha="center", color=INK2)
    for i, r in t.iterrows():
        y = i + 0.5; g = r.gene
        ax.text(0.0, y, f"{int(r['rank'])}", ha="left", va="center", fontsize=F2, color="#8a8a8a")
        ax.text(0.77, y, g, ha="right", va="center", fontsize=F2 + 0.2, fontweight="bold" if is_docked(g) else "normal")
        cell(ax, 0.86, y, CLS[cls(g)], 0.09, 0.78)
        L = XL * r.probability / PMAX
        cell(ax, X0 + L / 2, y, TUR, L, 0.72)
        ax.text(X0 + L + 0.04, y, f"{r.probability:.3f}", ha="left", va="center", fontsize=F2)
        for ox, v in ((OX1, r.OT_BPH), (OX2, r.OT_prostate_cancer)):
            fc = ot_color(v); cell(ax, ox, y, fc, 0.19, 0.78)
            lum = 0.299 * fc[0] + 0.587 * fc[1] + 0.114 * fc[2]
            if v >= 0.1: ax.text(ox, y, f"{v:.1f}"[1:] if v < 1 else "1", ha="center", va="center", fontsize=F2 - 1.5, color="white" if lum < 0.5 else INK, zorder=4)
    ftext(fig, 0.04, 0.62 + n * PITCH + 0.06, wrap("Probability; bold = docked target; chip = protein class (assigned from the target name). BPH / PCa = Open Targets association score with benign prostatic hyperplasia / prostate carcinoma (0–1; human orthologue by gene symbol).", 62), fontsize=F2 - 0.3, color=INK2, linespacing=1.0)
    # B rede
    letter(fig, 2.8, 0.0, "B")
    ftext(fig, 3.1, 0.05, wrap(f"STRING network of the {n} predicted targets (score ≥ 0.40)", 40), fontsize=FT, fontweight="bold", linespacing=0.95)
    BW, BH = 3.35, TOPB
    axb = axin(fig, 2.88, 0.62, BW, BH); bare(axb)
    ux = 1.62; axb.set_xlim(-ux, ux); axb.set_ylim(-ux * BH / BW, ux * BH / BW); axb.set_aspect("equal", adjustable="datalim")
    order = sorted(range(n), key=lambda i: (["Nuclear receptor", "Enzyme", "GPCR", "Ion channel", "Transporter", "Other"].index(cls(t.gene[i])), -t.probability[i]))
    R0 = 0.90; pos = {}
    for k, i in enumerate(order):
        a = np.pi / 2 - 2 * np.pi * (k + 0.5) / n; pos[i] = (R0 * np.cos(a), R0 * np.sin(a), a)
    nameidx = {}
    for i in range(n):
        for gname in str(t.genes[i]).split(";"): nameidx[gname.upper()] = i
    E = {}
    for _, e in edges.iterrows():
        a_, b_ = nameidx.get(str(e.preferredName_A).upper()), nameidx.get(str(e.preferredName_B).upper())
        if a_ is None or b_ is None or a_ == b_: continue
        k_ = tuple(sorted((a_, b_))); E[k_] = max(E.get(k_, 0), float(e.score))
    deg = {i: 0 for i in range(n)}
    for (a_, b_), s in sorted(E.items(), key=lambda kv: kv[1]):
        p0, p2 = np.array(pos[a_][:2]), np.array(pos[b_][:2]); c = (p0 + p2) / 2 * 0.2
        tt = np.linspace(0, 1, 40)[:, None]; curve = (1 - tt) ** 2 * p0 + 2 * (1 - tt) * tt * c + tt ** 2 * p2
        f_ = (s - 0.4) / 0.6
        axb.plot(curve[:, 0], curve[:, 1], color="#5d6d7e", lw=0.35 + 2.0 * f_, alpha=0.28 + 0.5 * f_, solid_capstyle="round", zorder=1)
        deg[a_] += 1; deg[b_] += 1
    for i in range(n):
        x, y, a = pos[i]; g = t.gene[i]; d = 4.6 + 13.0 * np.sqrt(t.probability[i] / 0.107)
        axb.scatter([x], [y], s=d ** 2, color=CLS[cls(g)], edgecolor="white", linewidth=0.5, zorder=3)
        if is_docked(g): axb.scatter([x], [y], s=(d + 4.6) ** 2, facecolor="none", edgecolor="black", linewidth=1.1, zorder=4)
        rot = np.degrees(a); dd = d + (4.6 if is_docked(g) else 0); off = 0.06 + dd / 2 / 72 / (BW / (2 * ux)); lx, ly = (R0 + off) * np.cos(a), (R0 + off) * np.sin(a)
        left = np.cos(a) < 0
        axb.text(lx, ly, g, rotation=rot + (180 if left else 0), rotation_mode="anchor", ha="right" if left else "left", va="center",
                 fontsize=F2, fontweight="bold" if is_docked(g) else "normal", zorder=5)
    yt, yb = ux * BH / BW, -ux * BH / BW
    axb.text(-ux, yt - 0.02, "Protein class", fontsize=F2 + 0.3, fontweight="bold", va="top", ha="left")
    present = [c for c in CLS if any(cls(g) == c for g in t.gene)]
    for k, c in enumerate(present):
        axb.scatter([-ux + 0.07], [yt - 0.17 - 0.115 * k], s=22, color=CLS[c], zorder=3); axb.text(-ux + 0.17, yt - 0.17 - 0.115 * k, c, fontsize=F2, va="center")
    axb.text(ux, yt - 0.02, "Docked target", fontsize=F2 + 0.3, fontweight="bold", va="top", ha="right")
    axb.scatter([ux - 0.62], [yt - 0.17], s=48, facecolor="none", edgecolor="black", lw=1.1); axb.text(ux - 0.52, yt - 0.17, "ring", fontsize=F2, va="center")
    axb.text(ux, yb + 0.40, "Edge = STRING score", fontsize=F2 + 0.3, fontweight="bold", va="bottom", ha="right")
    for k, (s, lab_) in enumerate(((0.4, "0.4"), (1.0, "1.0"))):
        axb.plot([ux - 0.72, ux - 0.52], [yb + 0.27 - 0.11 * k] * 2, color="#5d6d7e", lw=0.35 + 2.0 * (s - 0.4) / 0.6, alpha=0.28 + 0.5 * (s - 0.4) / 0.6)
        axb.text(ux - 0.46, yb + 0.27 - 0.11 * k, lab_, fontsize=F2, va="center")
    axb.text(-ux, yb + 0.40, "Node size = probability", fontsize=F2 + 0.3, fontweight="bold", va="bottom", ha="left")
    for k, pv in enumerate((0.01, 0.05, 0.10)):
        d = 4.6 + 13.0 * np.sqrt(pv / 0.107); xx = -ux + 0.10 + 0.52 * k
        axb.scatter([xx], [yb + 0.22], s=d ** 2, color="#d0d0d0", edgecolor="#8a8a8a", lw=0.5); axb.text(xx + 0.10 + d / 2 / 72 / (BW / (2 * ux)), yb + 0.22, f"{pv:g}", fontsize=F2, va="center")
    iso = sum(1 for i in range(n) if deg[i] == 0)
    axb.text(0, yb - 0.02, f"{len(E)} edges; {iso} of {n} targets have no link at this threshold", fontsize=F2 - 0.4, color=INK2, ha="center", va="bottom")
    # C Reactome
    y0 = 0.62 + TOPB + 0.45
    letter(fig, 0.02, y0 - 0.05, "C")
    ftext(fig, 0.3, y0, f"Reactome over-representation ({nc} clusters; one representative pathway per cluster)", fontsize=FT, fontweight="bold")
    axc = axin(fig, 2.55, y0 + 0.42, 2.15, nc * CP)
    mx = max(-np.log10(ct.fdr)); xmax = max(5, int(np.ceil(mx / 2) * 2) + 1)
    axc.set_xlim(0, xmax); axc.set_ylim(nc - 0.5, -0.5)
    axc.axvline(-np.log10(0.05), color="#222", ls=":", lw=1.0, zorder=1)
    for x in range(0, xmax + 1, 2): axc.axvline(x, color=GRID, lw=0.6, zorder=0)
    labs = []
    for i, r in ct.iterrows():
        ng = len(r.genes); sz = 60 + 26 * ng
        axc.scatter([-np.log10(r.fdr)], [i], s=sz, color="#2f6aa3", edgecolor="#1b3f63", lw=0.7, zorder=3)
        axc.text(-np.log10(r.fdr), i, str(ng), color="white", fontsize=F2 - 0.4, fontweight="bold", ha="center", va="center", zorder=4)
        labs.append(wrap(r.pathway, 46))
        gs = ", ".join(r.genes[:8]) + (", …" if len(r.genes) > 8 else "")
        ftext(fig, 4.78, y0 + 0.42 + (i + 0.5) * CP, wrap(gs, 30), fontsize=F2 - 0.6, color=INK2, va="center", linespacing=0.9)
    axc.set_yticks(range(nc)); axc.set_yticklabels(labs, fontsize=F2, linespacing=0.9, color=INK2)
    axc.tick_params(axis="y", length=0); axc.set_xticks(range(0, xmax + 1, 2)); axc.set_xlabel("−log10 FDR (number in dot = query genes)", fontsize=F2)
    for s in ("top", "right"): axc.spines[s].set_visible(False)
    ftext(fig, 4.78, y0 + 0.28, "Query genes", fontsize=F2, fontweight="bold")
    save(fig, "Fig1_alvos_rede_rato")

# =========================================================================== Fig 2
def fig2():
    fig = newfig(3.3)
    t = top.head(10)
    letter(fig, 0.02, 0.0, "A"); ftext(fig, 0.3, 0.05, "Ten highest-ranked targets (rat)", fontsize=FT, fontweight="bold")
    ax = axin(fig, 0.95, 0.42, 1.9, 2.25); ax.set_ylim(10 - 0.4, -0.6); ax.set_xlim(0, 0.13)
    for i, r in t.iterrows():
        ax.barh(i, r.probability, color=CLS[cls(r.gene)], edgecolor="black", lw=0.5, height=0.74, zorder=3)
        ax.text(r.probability + 0.002, i, f"{r.probability:.3f}", fontsize=F2, va="center")
    ax.set_yticks(range(10)); ax.set_yticklabels(t.gene, fontsize=F2 + 0.2)
    for lab_, g in zip(ax.get_yticklabels(), t.gene):
        if is_docked(g): lab_.set_fontweight("bold")
    ax.xaxis.grid(True, color=GRID, lw=0.6, zorder=0); ax.set_xticks([0, 0.04, 0.08, 0.12]); ax.tick_params(axis="y", length=0)
    ax.set_xlabel("SwissTargetPrediction probability", fontsize=F2)
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    letter(fig, 3.2, 0.0, "B"); ftext(fig, 3.5, 0.05, "Prediction vs prostate association", fontsize=FT, fontweight="bold")
    ax = axin(fig, 3.75, 0.42, 2.4, 2.25)
    d = top
    for _, r in d.iterrows():
        ax.scatter(r.probability, r.OT_prostate_cancer, s=18 + 150 * r.OT_BPH, color=CLS[cls(r.gene)], edgecolor="black", lw=0.5, alpha=0.9, zorder=3)
    offs = {"Ar": (-5, 6, "right"), "Slc6a4": (5, 3, "left"), "Pgr": (5, 5, "left"), "Nr3c1": (-5, 5, "right"), "Mgll": (5, 4, "left"), "Nr4a2": (5, -7, "left"), "Xbp1": (5, 3, "left")}
    for _, r in d.iterrows():
        if r.gene in offs:
            dx, dy, ha = offs[r.gene]
            ax.annotate(r.gene, (r.probability, r.OT_prostate_cancer), xytext=(dx, dy), textcoords="offset points", fontsize=F2, ha=ha, fontweight="bold" if is_docked(r.gene) else "normal", zorder=5)
    ax.set_xscale("log"); ax.set_xlim(6e-4, 0.25); ax.set_ylim(-0.04, 1.0)
    ax.yaxis.grid(True, color=GRID, lw=0.6, zorder=0); ax.set_xlabel("SwissTargetPrediction probability (log scale)", fontsize=F2)
    ax.set_ylabel("Open Targets: prostate carcinoma", fontsize=F2)
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    pres = [c for c in CLS if any(cls(g) == c for g in top.gene)]
    ftext(fig, 0.05, 3.1, "Bold = docked target; colour = class:", fontsize=F2, color=INK2)
    xx = 1.75
    for c in pres:
        fig.patches.append(Rectangle((xx / W, 1 - 3.17 / 3.3), 0.09 / W, 0.09 / 3.3, transform=fig.transFigure, fc=CLS[c], ec="none"))
        ftext(fig, xx + 0.13, 3.1, c, fontsize=F2, color=INK2); xx += 0.2 + 0.052 * len(c)
    ax.text(0.02, 0.98, "Point size = association with benign\nprostatic hyperplasia", transform=ax.transAxes, fontsize=F2 - 0.6, color=INK2, va="top", linespacing=1.0)
    save(fig, "Fig2_top10_e_associacao_prostata")

# =========================================================================== Fig 3
def fig3():
    s = pd.read_csv(os.path.join(R3, "sensibilidade_topK_rato_TUR.csv"))
    fig = newfig(3.45)
    letter(fig, 0.02, 0.0, "A"); ftext(fig, 0.3, 0.05, wrap("Nuclear-receptor enrichment at each Top K cutoff", 36), fontsize=FT, fontweight="bold", linespacing=0.95)
    ax = axin(fig, 0.6, 0.55, 2.3, 1.95); ax.set_ylim(0, 8.2); ax.set_xlim(-0.6, 2.6)
    for i, r in s.iterrows():
        ax.bar(i, -np.log10(r.NR_fdr), color="#2f6aa3", edgecolor="#1b3f63", lw=0.6, width=0.6, zorder=3)
        ax.text(i, -np.log10(r.NR_fdr) + 0.12, f"{int(r.NR_genes_found)} genes", fontsize=F2, ha="center", va="bottom")
        ax.text(i, -0.2, f"{int(r.n_pathways)} pathways\n{int(r.n_clusters)} clusters", fontsize=F2 - 0.7, ha="center", va="top", color=INK2, linespacing=0.95, clip_on=False)
    ax.axhline(-np.log10(0.05), color="#222", ls=":", lw=1.0, zorder=2)
    ax.set_xticks(range(3)); ax.set_xticklabels([f"Top {int(k)}" for k in s.K], fontsize=F2); ax.tick_params(axis="x", pad=26)
    ax.set_ylabel("−log10 FDR", fontsize=F2); ax.yaxis.grid(True, color=GRID, lw=0.6, zorder=0)
    for sp_ in ("top", "right"): ax.spines[sp_].set_visible(False)
    ftext(fig, 0.05, 3.0, wrap("The Reactome pathway 'Nuclear Receptor transcription pathway' was the best-ranked one at every cutoff; dotted line = FDR 0.05.", 62), fontsize=F2 - 0.6, color=INK2, linespacing=1.0)
    # B escada de posicoes
    letter(fig, 3.2, 0.0, "B"); ftext(fig, 3.5, 0.05, wrap("Rank of the androgen-axis genes among the rat predictions", 36), fontsize=FT, fontweight="bold", linespacing=0.95)
    axis = ["Ar", "Pgr", "Nr3c2", "Nr3c1", "Shbg", "Cyp19a1", "Cyp17a1", "Hsd17b3", "Srd5a1", "Hsd11b2", "Hsd11b1", "Srd5a2", "Esr1", "Esr2"]
    rk = dict(zip(stp.gene, stp["rank"]))
    ax = axin(fig, 4.3, 0.55, 1.85, 2.2); n = len(axis); ax.set_ylim(n - 0.4, -0.6); ax.set_xlim(0, 74)
    for k_ in (10, 25, 50): ax.axvline(k_, color="#555", ls=":", lw=0.9, zorder=1)
    for k_ in (10, 25, 50): ax.text(k_, -0.75, f"K={k_}", fontsize=F2 - 0.8, ha="center", va="bottom", color=INK2)
    for i, g in enumerate(axis):
        if i % 2 == 0: ax.axhspan(i - 0.5, i + 0.5, color="#f3f3f3", zorder=0)
        if g in rk:
            ax.scatter(rk[g], i, s=34, color=CLS[cls(g)], edgecolor="black", lw=0.5, zorder=3); ax.text(rk[g] + 2, i, str(int(rk[g])), fontsize=F2 - 0.5, va="center", color=INK2)
        else:
            ax.scatter(69, i, s=26, facecolor="white", edgecolor="#8a8a8a", lw=0.8, zorder=3)
    ax.set_yticks(range(n)); ax.set_yticklabels(axis, fontsize=F2)
    for lab_, g in zip(ax.get_yticklabels(), axis):
        if is_docked(g): lab_.set_fontweight("bold")
    ax.set_xticks([1, 20, 40, 60]); ax.set_xlabel("Rank in the STP list\n(hollow = not predicted)", fontsize=F2, linespacing=1.0); ax.tick_params(axis="y", length=0)
    for sp_ in ("top", "right", "left"): ax.spines[sp_].set_visible(False)
    save(fig, "Fig3_sensibilidade_corte_e_eixo_androgenico")

# =========================================================================== Fig 4: docking
def fig4():
    res = pd.read_csv(os.path.join(DK, "resumo_docking_por_receptor.csv"))
    red = pd.read_csv(os.path.join(SUP, "TabS_redocking_validacao.csv")).set_index("gene")
    sc = pd.read_csv(os.path.join(SUP, "TabS_docking_escores_ocupacao.csv"))
    vin = pd.read_csv(os.path.join(DK, "TabS_docking_Vinardo_robustez.csv"))
    GREEN, RED = "#1b7f3b", "#c0392b"
    genes = list(res.gene); ng = len(genes)
    def tag(g):
        s = str(red.loc[g, "species"]); return "R" if s.startswith("Rattus") else "M" if s.startswith("Mus") else "H"
    def lab(g): return f"{g} · {red.loc[g, 'pdb']} ({tag(g)})"
    def sd_text(sd): return "±<0.1" if sd < 0.05 else f"±{sd:.1f}"
    def heat(ax_, rows, cols, getv, getsd, vmin, vmax, w=0.9, h=0.92, fs=7.4):
        for i, g in enumerate(rows):
            for j, c in enumerate(cols):
                v = getv(g, c)
                if v is None or (isinstance(v, float) and np.isnan(v)):
                    cell(ax_, j, i, "white", w, h, ec="#bdbdbd", lw=0.6); ax_.text(j, i, "–", ha="center", va="center", fontsize=F, color="#8a8a8a"); continue
                fc = CMAP(0.04 + 0.92 * float(np.clip((vmax - v) / (vmax - vmin), 0, 1)))
                lum = 0.299 * fc[0] + 0.587 * fc[1] + 0.114 * fc[2]; tc = "white" if lum < 0.5 else INK
                cell(ax_, j, i, fc, w, h); sdv = getsd(g, c)
                if sdv is None: ax_.text(j, i, f"{v:.1f}".replace("-", "−"), ha="center", va="center", fontsize=fs, fontweight="bold", color=tc, zorder=3)
                else:
                    ax_.text(j, i - 0.13, f"{v:.1f}".replace("-", "−"), ha="center", va="center", fontsize=fs, fontweight="bold", color=tc, zorder=3)
                    ax_.text(j, i + 0.27, sd_text(sdv), ha="center", va="center", fontsize=F2 - 1.3, color=tc, zorder=3)
    RP, HP = 0.2, 0.33
    Hh = 0.5 + ng * HP
    H5 = 0.42 + 0.3 + ng * RP + 0.6 + 0.25 + Hh + 0.95
    fig = newfig(H5)
    letter(fig, 0.02, 0.0, "A"); ftext(fig, 0.3, 0.05, wrap("Redocking of the co-crystallised ligand (mean ± SD of five runs)", 44), fontsize=FT, fontweight="bold", linespacing=0.95)
    axa = axin(fig, 1.35, 0.42 + 0.3, 1.8, ng * RP); axa.set_ylim(ng - 0.5, -0.5); axa.set_xlim(0, 8.2)
    axa.axvspan(0, 2.0, color="#d9ead3", zorder=0.8, alpha=0.9)
    for i, g in enumerate(genes):
        if i % 2 == 0: axa.axhspan(i - 0.5, i + 0.5, color="#f3f3f3", zorder=0.5)
    axa.axvline(2.0, color="#444", ls="--", lw=1.1, zorder=1)
    for i, g in enumerate(genes):
        r = red.loc[g]; c = GREEN if r.passes else RED
        axa.errorbar(r.rmsd_top_mean, i, xerr=r.rmsd_top_sd, fmt="o", ms=4.2, color=c, ecolor=c, elinewidth=0.9, capsize=1.6, zorder=3)
    axa.set_yticks(range(ng)); axa.set_yticklabels([lab(g) for g in genes], fontsize=F2 - 0.3)
    for tl, g in zip(axa.get_yticklabels(), genes): tl.set_color(GREEN if red.loc[g, "passes"] else RED)
    axa.set_xticks([0, 2, 4, 6, 8]); axa.tick_params(axis="y", length=0); axa.set_xlabel("Redocking RMSD (Å)", fontsize=F2)
    for s_ in ("top", "right"): axa.spines[s_].set_visible(False)
    ftext(fig, 1.35, 0.42 + 0.3 + ng * RP + 0.5, wrap("dashed = 2.0 Å criterion; green = validated, red = not validated", 52), fontsize=F2 - 0.4, color=INK2, linespacing=0.95)
    letter(fig, 3.45, 0.0, "B"); ftext(fig, 3.75, 0.05, wrap("Vinardo robustness check: best mode in the site", 38), fontsize=FT, fontweight="bold", linespacing=0.95)
    vg = list(dict.fromkeys(vin.gene)); vc = ["TUR", "DHT", "ref"]; VH = 0.34
    axv = axin(fig, 4.45, 0.42 + 0.34, 1.7, len(vg) * VH); axv.set_xlim(-0.55, 2.55); axv.set_ylim(len(vg) - 0.5, -0.5); bare(axv)
    def vget(g, c):
        d = vin[(vin.gene == g) & (vin.ligand == c)]; return None if d.empty else d.best_in_site.iloc[0]
    heat(axv, vg, vc, vget, lambda g, c: None, -11.0, -3.0, fs=7.2)
    for j, c in enumerate(vc): ftext(fig, 4.45 + (j + 0.55) / 3.1 * 1.7, 0.42 + 0.05, {"ref": "Co-cryst."}.get(c, c), fontsize=F2, fontweight="bold", color=LIG[c], ha="center")
    for i, g in enumerate(vg): ftext(fig, 4.38, 0.42 + 0.34 + (i + 0.5) * VH, lab(g), fontsize=F2 - 0.6, ha="right", va="center")
    for j, c in enumerate(vc): axv.plot([j - 0.45, j + 0.45], [-0.62, -0.62], color=LIG[c], lw=2.2, clip_on=False)
    ftext(fig, 3.75, 0.42 + 0.34 + len(vg) * VH + 0.12, wrap("Darker = more favourable (kcal mol$^{-1}$); – = no sampled mode inside the site", 44), fontsize=F2 - 0.4, color=INK2, linespacing=0.95)
    y1 = 0.42 + 0.3 + ng * RP + 0.6 + 0.25
    letter(fig, 0.02, y1 - 0.02, "C"); ftext(fig, 0.3, y1 + 0.03, "Vina: best mode in the orthosteric site", fontsize=FT, fontweight="bold")
    cols5 = ["TUR", "DHT", "TES", "ref"]; HL, HW = 1.5, 2.4
    axh = axin(fig, HL, y1 + 0.48, HW, ng * HP); axh.set_xlim(-0.55, 3.55); axh.set_ylim(ng - 0.5, -0.5); bare(axh)
    scx = sc.set_index(["gene", "ligand"]); rs = res.set_index("gene")
    def gv(g, c):
        r = rs.loc[g]; return {"TUR": r.TUR_best_in_site, "DHT": r.DHT_best_in_site, "TES": r.TES_best_in_site, "ref": r.ref_best}[c]
    def gsd(g, c):
        if c == "ref":
            try: return float(scx.loc[(g, "TUR"), "ref_sd"])
            except Exception: return None
        try:
            v = scx.loc[(g, c), "in_site_sd"]; return None if pd.isna(v) else float(v)
        except Exception: return None
    heat(axh, genes, cols5, gv, gsd, -14.0, -3.0)
    for j, c in enumerate(cols5):
        ftext(fig, HL + (j + 0.55) / 4.1 * HW, y1 + 0.28, "Co-cryst. ligand" if c == "ref" else c, fontsize=F2 - (0.5 if c == "ref" else 0), fontweight="bold", color=LIG[c], ha="center")
        axh.plot([j - 0.45, j + 0.45], [-0.62, -0.62], color=LIG[c], lw=2.2, clip_on=False)
    for i, g in enumerate(genes): ftext(fig, HL - 0.08, y1 + 0.48 + (i + 0.5) * HP, lab(g), fontsize=F2 - 0.3, ha="right", va="center", color=GREEN if red.loc[g, "passes"] else RED)
    letter(fig, 4.1, y1 - 0.02, "D"); ftext(fig, 4.4, y1 + 0.03, wrap("Modes inside the site (%)", 26), fontsize=FT, fontweight="bold", linespacing=0.95)
    axp = axin(fig, 4.45, y1 + 0.48, 1.75, ng * HP); axp.set_ylim(ng - 0.5, -0.5); axp.set_xlim(-6, 106)
    for i in range(ng):
        if i % 2 == 0: axp.axhspan(i - 0.5, i + 0.5, color="#f3f3f3", zorder=0)
    for x in (0, 50, 100): axp.axvline(x, color=GRID, lw=0.7, zorder=0)
    for j, c in enumerate(("TUR", "DHT", "TES")):
        for i, g in enumerate(genes):
            v = rs.loc[g][f"{c}_pct_modes_in_site"]; axp.scatter([v], [i + (j - 1) * 0.2], s=15, color=LIG[c], edgecolor="white", lw=0.3, zorder=3)
    axp.set_yticks([]); axp.set_xticks([0, 50, 100]); axp.tick_params(axis="x", labelsize=F2)
    for s_ in ("top", "right", "left"): axp.spines[s_].set_visible(False)
    for k, c in enumerate(("TUR", "DHT", "TES")):
        fig.add_artist(Line2D([(4.45 + 0.04 + 0.6 * k) / W], [1 - (y1 + 0.40) / H5], marker="o", ms=3.8, color=LIG[c], lw=0, transform=fig.transFigure))
        ftext(fig, 4.45 + 0.09 + 0.6 * k, y1 + 0.40, c, fontsize=F2 - 0.3, va="center", color=LIG[c], fontweight="bold")
    ftext(fig, 0.05, y1 + 0.48 + ng * HP + 0.38, wrap("Darker = more negative score (kcal mol$^{-1}$); ± = SD of five seeds; – = no sampled mode occupying the site (scores are not compared across receptors). Structure species in brackets: R = rat, M = mouse, H = human orthologue (no rat structure with a ligand in the site was available; pocket conservation with rat in the report). PPARG: redocking not validated.", 118), fontsize=F2 - 0.4, color=INK2, linespacing=0.95)
    save(fig, "Fig4_redocking_docking")

# =========================================================================== Fig 5: dinamica molecular (AR de rato)
def fig5():
    SYS = [("AR_DHT", "AR (rat) + DHT", "crystal pose, control", LIG["DHT"]), ("AR_TUR_forcada", "AR (rat) + turkesterone", "forced pose, exploratory", TUR)]
    HR = 1.78; fig = newfig(0.12 + 2 * HR + 0.5)
    for r_, (sysn, ttl, sub, colr) in enumerate(SYS):
        yt = 0.12 + r_ * HR
        letter(fig, 0.0, yt - 0.06, "AB"[r_])
        fig.add_artist(Rectangle((0.42 / W, 1 - (yt + 0.13) / fig.get_figheight()), 0.07 / W, 0.17 / fig.get_figheight(), transform=fig.transFigure, fc=colr, ec="none"))
        ftext(fig, 0.55, yt - 0.02, ttl, fontsize=FT, fontweight="bold"); ftext(fig, W - 0.05, yt + 0.0, sub, fontsize=F2, color=INK2, ha="right")
        for c_, (key, yl) in enumerate((("rmsd_lig", "Ligand RMSD (Å)"), ("disp_lig", "Ligand COM shift (Å)"), ("rmsd_ca", "Cα RMSD (Å)"))):
            ax = axin(fig, 0.6 + c_ * 2.05, yt + 0.3, 1.5, 1.08)
            for rd in sorted(glob.glob(os.path.join(MDD, sysn, "rep*"))):
                fcsv = os.path.join(rd, "series.csv")
                if not os.path.exists(fcsv): continue
                rr = int(rd[-1]); d = pd.read_csv(fcsv)
                ax.plot(d.t_ns - d.t_ns.min(), d[key], color=dark(colr, 1.0), lw=0.9, alpha=1.0 if rr == 1 else 0.55, ls="-" if rr == 1 else (0, (3, 1.5)), label=f"replicate {rr}", zorder=3)
            ax.set_ylim(bottom=0); ax.yaxis.grid(True, color=GRID, lw=0.6, zorder=0); ax.set_xlim(0, 10)
            ax.set_ylabel(yl, fontsize=F2); ax.tick_params(labelsize=F2)
            if r_ == 1: ax.set_xlabel("time (ns)", fontsize=F2)
            else: ax.set_xticklabels([])
            for s_ in ("top", "right"): ax.spines[s_].set_visible(False)
            if r_ == 0 and c_ == 2: ax.legend(fontsize=F2 - 0.6, frameon=False, loc="lower right", handlelength=1.6)
    ftext(fig, 0.05, 0.12 + 2 * HR + 0.05, wrap("Pilot simulations (OpenMM, explicit solvent). The forced pose starts from a docking mode that does not occupy the orthosteric site; exploratory, 5 ns, one replicate.", 128), fontsize=F2 - 0.4, color=INK2)
    save(fig, "Fig5_dinamica_molecular_AR_rato")

if __name__ == "__main__":
    for f in (fig1, fig2, fig3, fig4, fig5): f()
    print("ok")
