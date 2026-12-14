# -*- coding: utf-8 -*-
"""Figuras redesenhadas para a versao final: Fig5 (validacao do protocolo + conservacao do bolso), Fig6 (docking), Fig8 (dinamica molecular)."""
import os
HERE = os.path.dirname(os.path.abspath(__file__))
import os, sys, glob
sys.path.insert(0, os.path.join(HERE, "..", "figuras"))
import acommon
from acommon import *
import pandas as pd
from matplotlib.lines import Line2D
GREEN, RED = "#1b7f3b", "#c0392b"

def _data():
    res = pd.read_csv(os.path.join(DK, "resumo_docking_por_receptor.csv"))
    red = pd.read_csv(os.path.join(SUP, "TabS_redocking_validacao.csv")).set_index("gene")
    sc = pd.read_csv(os.path.join(SUP, "TabS_docking_escores_ocupacao.csv"))
    vin = pd.read_csv(os.path.join(DK, "TabS_docking_Vinardo_robustez.csv"))
    pk = pd.read_csv(os.path.join(BASE, "codigo", "docking", "estudos", "ecdisteroides_dht_prostata", "results", "pocket_conservation.csv")).set_index("gene")
    return res, red, sc, vin, pk

def _lab(red, g):
    s = str(red.loc[g, "species"]); t = "R" if s.startswith("Rattus") else "M" if s.startswith("Mus") else "H"
    return f"{g} · {red.loc[g, 'pdb']} ({t})"

# ------------------------------------------------------------------ Fig 5
def fig5_validacao():
    res, red, sc, vin, pk = _data(); genes = list(res.gene); ng = len(genes); RP = 0.215
    T = 0.78; H = T + ng * RP + 0.95
    fig = newfig(H)
    letter(fig, 0.02, 0.0, "A"); ftext(fig, 0.3, 0.05, wrap("Redocking of the co-crystallised ligand (mean ± SD of five runs)", 40), fontsize=FT, fontweight="bold", linespacing=0.95)
    axa = axin(fig, 1.55, T, 1.9, ng * RP); axa.set_ylim(ng - 0.5, -0.5); axa.set_xlim(0, 8.2)
    axa.axvspan(0, 2.0, color="#d9ead3", zorder=0.8, alpha=0.9)
    for i in range(ng):
        if i % 2 == 0: axa.axhspan(i - 0.5, i + 0.5, color="#f3f3f3", zorder=0.5)
    axa.axvline(2.0, color="#444", ls="--", lw=1.1, zorder=1)
    for i, g in enumerate(genes):
        r = red.loc[g]; c = GREEN if r.passes else RED
        axa.errorbar(r.rmsd_top_mean, i, xerr=r.rmsd_top_sd, fmt="o", ms=4.2, color=c, ecolor=c, elinewidth=0.9, capsize=1.6, zorder=3)
    axa.set_yticks(range(ng)); axa.set_yticklabels([_lab(red, g) for g in genes], fontsize=F2 - 0.3)
    for tl, g in zip(axa.get_yticklabels(), genes): tl.set_color(GREEN if red.loc[g, "passes"] else RED)
    axa.set_xticks([0, 2, 4, 6, 8]); axa.tick_params(axis="y", length=0); axa.set_xlabel("Redocking RMSD (Å)", fontsize=F2)
    for s_ in ("top", "right"): axa.spines[s_].set_visible(False)
    ftext(fig, 1.55 + 0.02, T - 0.17, "dashed = 2.0 Å criterion", fontsize=F2 - 0.5, color=INK2)
    letter(fig, 3.6, 0.0, "B"); ftext(fig, 3.9, 0.05, wrap("Pocket residues identical to the rat protein", 34), fontsize=FT, fontweight="bold", linespacing=0.95)
    axb = axin(fig, 4.15, T, 1.55, ng * RP); axb.set_ylim(ng - 0.5, -0.5); axb.set_xlim(0, 100)
    for i in range(ng):
        if i % 2 == 0: axb.axhspan(i - 0.5, i + 0.5, color="#f3f3f3", zorder=0.5)
    for i, g in enumerate(genes):
        p = pk.loc[g]
        if str(p.n_identical) == "n.a.": v, txt, hatch = 100, "rat", "////"
        else: v, txt, hatch = float(p.pct_identical), f"{int(p.n_identical)}/{int(p.n_pocket)}", None
        axb.barh(i, v, height=0.62, color="#2f6aa3" if v >= 99.9 else "#d98c3f", edgecolor="#1b3f63" if v >= 99.9 else "#8a5a1f", lw=0.5, hatch=hatch, zorder=3)
        axb.text(v - 3 if v > 60 else v + 3, i, txt, ha="right" if v > 60 else "left", va="center", fontsize=F2 - 1.0, color="white" if v >= 99.9 else INK, zorder=4)
    axb.set_yticks([]); axb.set_xticks([0, 50, 100]); axb.set_xlabel("Identical pocket residues (%)", fontsize=F2)
    for s_ in ("top", "right", "left"): axb.spines[s_].set_visible(False)
    ftext(fig, 0.05, T + ng * RP + 0.52, wrap("(A) Green = validated (≤ 2.0 Å), red = not validated (both PPARG structures). Structure species in brackets: R = rat, M = mouse, H = human orthologue (no rat structure with a ligand in the site was available). (B) Residues of the orthosteric pocket (any atom within 4.5 Å of the crystal ligand) that are identical in the rat orthologue, as n identical / n pocket residues; the rat AR structure is the reference (hatched).", 118), fontsize=F2 - 0.5, color=INK2, linespacing=0.98)
    save(fig, "Fig5_validacao_redocking_e_bolso")

# ------------------------------------------------------------------ Fig 6
def _heat(ax_, rows, cols, getv, getsd, vmin, vmax, fs=7.4):
    for i, g in enumerate(rows):
        for j, c in enumerate(cols):
            v = getv(g, c)
            if v is None or (isinstance(v, float) and np.isnan(v)):
                cell(ax_, j, i, "white", 0.9, 0.92, ec="#bdbdbd", lw=0.6); ax_.text(j, i, "–", ha="center", va="center", fontsize=F, color="#8a8a8a"); continue
            fc = CMAP(0.04 + 0.92 * float(np.clip((vmax - v) / (vmax - vmin), 0, 1))); lum = 0.299 * fc[0] + 0.587 * fc[1] + 0.114 * fc[2]; tc = "white" if lum < 0.5 else INK
            cell(ax_, j, i, fc, 0.9, 0.92); sdv = getsd(g, c); vt = f"{v:.1f}".replace("-", "−")
            if sdv is None: ax_.text(j, i, vt, ha="center", va="center", fontsize=fs, fontweight="bold", color=tc, zorder=3)
            else:
                ax_.text(j, i - 0.13, vt, ha="center", va="center", fontsize=fs, fontweight="bold", color=tc, zorder=3)
                ax_.text(j, i + 0.27, "±<0.1" if sdv < 0.05 else f"±{sdv:.1f}", ha="center", va="center", fontsize=F2 - 1.3, color=tc, zorder=3)

def fig6_docking():
    res, red, sc, vin, pk = _data(); genes = list(res.gene); ng = len(genes); HP = 0.325
    rs = res.set_index("gene"); scx = sc.set_index(["gene", "ligand"])
    T1 = 0.78; yC = T1 + ng * HP + 0.42; VG = list(dict.fromkeys(vin.gene)); VH = 0.34; T2 = yC + 0.78
    H = T2 + len(VG) * VH + 0.75
    fig = newfig(H)
    # A
    letter(fig, 0.02, 0.0, "A"); ftext(fig, 0.3, 0.05, "Vina: best mode in the orthosteric site (kcal mol$^{-1}$)", fontsize=FT, fontweight="bold")
    cols = ["TUR", "DHT", "TES", "ref"]; HL, HW = 1.55, 2.4
    axh = axin(fig, HL, T1, HW, ng * HP); axh.set_xlim(-0.55, 3.55); axh.set_ylim(ng - 0.5, -0.5); bare(axh)
    def gv(g, c): r = rs.loc[g]; return {"TUR": r.TUR_best_in_site, "DHT": r.DHT_best_in_site, "TES": r.TES_best_in_site, "ref": r.ref_best}[c]
    def gsd(g, c):
        try:
            if c == "ref": return float(scx.loc[(g, "TUR"), "ref_sd"])
            v = scx.loc[(g, c), "in_site_sd"]; return None if pd.isna(v) else float(v)
        except Exception: return None
    _heat(axh, genes, cols, gv, gsd, -14.0, -3.0)
    for j, c in enumerate(cols):
        ftext(fig, HL + (j + 0.55) / 4.1 * HW, T1 - 0.2, "Co-cryst. ligand" if c == "ref" else c, fontsize=F2 - (0.5 if c == "ref" else 0), fontweight="bold", color=LIG[c], ha="center")
        axh.plot([j - 0.45, j + 0.45], [-0.62, -0.62], color=LIG[c], lw=2.2, clip_on=False)
    for i, g in enumerate(genes): ftext(fig, HL - 0.08, T1 + (i + 0.5) * HP, _lab(red, g), fontsize=F2 - 0.3, ha="right", va="center", color=GREEN if red.loc[g, "passes"] else RED)
    # B
    letter(fig, 4.1, 0.0, "B"); ftext(fig, 4.4, 0.05, "Modes inside the site (%)", fontsize=FT, fontweight="bold")
    axp = axin(fig, 4.45, T1, 1.75, ng * HP); axp.set_ylim(ng - 0.5, -0.5); axp.set_xlim(-6, 106)
    for i in range(ng):
        if i % 2 == 0: axp.axhspan(i - 0.5, i + 0.5, color="#f3f3f3", zorder=0)
    for x in (0, 50, 100): axp.axvline(x, color=GRID, lw=0.7, zorder=0)
    for j, c in enumerate(("TUR", "DHT", "TES")):
        for i, g in enumerate(genes): axp.scatter([rs.loc[g][f"{c}_pct_modes_in_site"]], [i + (j - 1) * 0.2], s=15, color=LIG[c], edgecolor="white", lw=0.3, zorder=3)
    axp.set_yticks([]); axp.set_xticks([0, 50, 100]); axp.tick_params(axis="x", labelsize=F2)
    for s_ in ("top", "right", "left"): axp.spines[s_].set_visible(False)
    for k, c in enumerate(("TUR", "DHT", "TES")):
        fig.add_artist(Line2D([(4.49 + 0.6 * k) / W], [1 - (T1 - 0.2) / H], marker="o", ms=3.8, color=LIG[c], lw=0, transform=fig.transFigure))
        ftext(fig, 4.54 + 0.6 * k, T1 - 0.2, c, fontsize=F2 - 0.3, va="center", color=LIG[c], fontweight="bold")
    # C
    letter(fig, 0.02, yC, "C"); ftext(fig, 0.3, yC + 0.05, "Vinardo check: best score in the site (kcal mol$^{-1}$)", fontsize=FT, fontweight="bold")
    vc = ["TUR", "DHT", "ref"]
    axv = axin(fig, HL, T2, 1.8, len(VG) * VH); axv.set_xlim(-0.55, 2.55); axv.set_ylim(len(VG) - 0.5, -0.5); bare(axv)
    def vget(g, c):
        d = vin[(vin.gene == g) & (vin.ligand == c)]; return None if d.empty else d.best_in_site.iloc[0]
    _heat(axv, VG, vc, vget, lambda g, c: None, -11.0, -3.0, fs=7.2)
    for j, c in enumerate(vc):
        ftext(fig, HL + (j + 0.55) / 3.1 * 1.8, T2 - 0.2, {"ref": "Co-cryst."}.get(c, c), fontsize=F2, fontweight="bold", color=LIG[c], ha="center"); axv.plot([j - 0.45, j + 0.45], [-0.62, -0.62], color=LIG[c], lw=2.2, clip_on=False)
    for i, g in enumerate(VG): ftext(fig, HL - 0.08, T2 + (i + 0.5) * VH, _lab(red, g), fontsize=F2 - 0.3, ha="right", va="center", color=GREEN)
    # D
    letter(fig, 4.1, yC, "D"); ftext(fig, 4.4, yC + 0.05, wrap("Turkesterone modes inside the site (%): Vina vs Vinardo", 30), fontsize=FT, fontweight="bold", linespacing=0.95)
    axd = axin(fig, 4.45, T2, 1.75, len(VG) * VH); axd.set_ylim(len(VG) - 0.5, -0.5); axd.set_xlim(-6, 106)
    for i in range(len(VG)):
        if i % 2 == 0: axd.axhspan(i - 0.5, i + 0.5, color="#f3f3f3", zorder=0)
    for x in (0, 50, 100): axd.axvline(x, color=GRID, lw=0.7, zorder=0)
    for i, g in enumerate(VG):
        v1 = float(rs.loc[g]["TUR_pct_modes_in_site"]); v2 = float(vin[(vin.gene == g) & (vin.ligand == "TUR")].pct_in_site.iloc[0])
        axd.plot([v1, v2], [i, i], color="#999", lw=0.8, zorder=2); axd.scatter([v1], [i], s=22, color=TUR, edgecolor="white", lw=0.4, zorder=3); axd.scatter([v2], [i], s=22, facecolor="white", edgecolor=TUR, lw=1.0, zorder=3)
    axd.set_yticks([]); axd.set_xticks([0, 50, 100]); axd.tick_params(axis="x", labelsize=F2)
    for s_ in ("top", "right", "left"): axd.spines[s_].set_visible(False)
    fig.add_artist(Line2D([4.49 / W], [1 - (T2 - 0.2) / H], marker="o", ms=3.8, color=TUR, lw=0, transform=fig.transFigure)); ftext(fig, 4.54, T2 - 0.2, "Vina", fontsize=F2 - 0.3, va="center", color=TUR, fontweight="bold")
    fig.add_artist(Line2D([5.05 / W], [1 - (T2 - 0.2) / H], marker="o", ms=3.8, mfc="white", mec=TUR, lw=0, transform=fig.transFigure)); ftext(fig, 5.10, T2 - 0.2, "Vinardo", fontsize=F2 - 0.3, va="center", color=TUR, fontweight="bold")
    ftext(fig, 0.05, T2 + len(VG) * VH + 0.2, wrap("Darker = more negative score; ± = SD of five seeds (A) or single best mode (C); – = no sampled mode occupying the site (scores are not compared across receptors). TUR = turkesterone, DHT = dihydrotestosterone, TES = testosterone. R = rat, M = mouse, H = human orthologue structure; green = redocking validated, red = not validated.", 118), fontsize=F2 - 0.5, color=INK2, linespacing=0.98)
    save(fig, "Fig6_docking_Vina_Vinardo")

# ------------------------------------------------------------------ Fig 8
def fig8_md():
    SYS = [("AR_DHT", "AR (rat) + DHT", "crystal pose, control", LIG["DHT"]), ("AR_TUR_forcada", "AR (rat) + turkesterone", "forced pose, exploratory", TUR)]
    COLS = [("rmsd_lig", "Ligand RMSD (Å)", 3.0, 2.5, "criterion 2.5 Å"), ("disp_lig", "Ligand COM shift (Å)", 6.0, 5.0, "criterion 5 Å"), ("rmsd_ca", "Cα RMSD (Å)", 3.0, None, None)]
    HR = 1.95; fig = newfig(0.12 + 2 * HR + 0.55)
    for r_, (sysn, ttl, sub, colr) in enumerate(SYS):
        yt = 0.12 + r_ * HR
        letter(fig, 0.0, yt - 0.06, "AB"[r_])
        fig.add_artist(Rectangle((0.42 / W, 1 - (yt + 0.13) / fig.get_figheight()), 0.07 / W, 0.17 / fig.get_figheight(), transform=fig.transFigure, fc=colr, ec="none"))
        ftext(fig, 0.55, yt - 0.02, ttl, fontsize=FT, fontweight="bold"); ftext(fig, W - 0.05, yt + 0.0, sub, fontsize=F2, color=INK2, ha="right")
        for c_, (key, yl, ymax, crit, ctxt) in enumerate(COLS):
            ax = axin(fig, 0.62 + c_ * 2.05, yt + 0.3, 1.48, 1.12)
            ax.set_ylim(0, ymax); ax.set_xlim(0, 10); ax.yaxis.grid(True, color=GRID, lw=0.6, zorder=0)
            means = []
            for rd in sorted(glob.glob(os.path.join(MDD, sysn, "rep*"))):
                fcsv = os.path.join(rd, "series.csv")
                if not os.path.exists(fcsv): continue
                rr = int(rd[-1]); d = pd.read_csv(fcsv); x = d.t_ns - d.t_ns.min()
                ax.plot(x, d[key], color=dark(colr, 1.0), lw=0.8, alpha=1.0 if rr == 1 else 0.55, ls="-" if rr == 1 else (0, (3, 1.5)), label=f"replicate {rr}", zorder=3)
                means.append((rr, d[key][x > x.max() / 2].mean()))
                last = x.max()
            if crit is not None:
                ax.axhline(crit, color="#b22222", ls="--", lw=0.9, zorder=2)
                if r_ == 0: ax.text(9.9, crit + ymax * 0.03, ctxt, color="#b22222", fontsize=F2 - 1.1, ha="right", va="bottom")
            if last < 9.9:
                ax.axvspan(last, 10, color="#efefef", zorder=0.5)
                ax.text((last + 10) / 2, ymax * 0.5, "not\nsimulated", fontsize=F2 - 1.3, color="#8a8a8a", ha="center", va="center", linespacing=0.95)
            ax.set_title("mean (2nd half): " + (" / ".join(f"{m:.2f}" for _, m in means)), fontsize=F2 - 1.0, color=INK2, loc="left", pad=2)
            ax.set_ylabel(yl, fontsize=F2); ax.set_xlabel("time (ns)", fontsize=F2); ax.tick_params(labelsize=F2); ax.set_xticks([0, 2, 4, 6, 8, 10])
            for s_ in ("top", "right"): ax.spines[s_].set_visible(False)
            if r_ == 0 and c_ == 2: ax.legend(fontsize=F2 - 0.6, frameon=False, loc="lower right", handlelength=1.6)
    ftext(fig, 0.05, 0.12 + 2 * HR + 0.08, wrap("Pilot simulations (OpenMM, explicit solvent). Dashed red lines = stability criteria fixed beforehand (ligand RMSD ≤ 2.5 Å; COM shift ≤ 5 Å). The forced pose starts from the steroid core of turkesterone aligned to DHT, because no docking mode occupies the orthosteric site; exploratory, 5 ns, one replicate. Numbers in the panels = mean over the second half of the trajectory, the window used for the stability criteria (replicate 1 / replicate 2).", 126), fontsize=F2 - 0.5, color=INK2, linespacing=0.98)
    save(fig, "Fig8_dinamica_molecular_AR_rato")
