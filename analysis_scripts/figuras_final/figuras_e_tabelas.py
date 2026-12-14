# -*- coding: utf-8 -*-
"""Documento 'figure and tables.docx': figuras e tabelas com titulos e legendas (ingles), versao final turkesterona/rato/prostata."""
import os
HERE = os.path.dirname(os.path.abspath(__file__))
import os, sys
sys.stdout.reconfigure(encoding="utf-8"); sys.path.insert(0, os.path.join(HERE, "..", "figuras"))
import pandas as pd, numpy as np
from docx import Document
from docx.shared import Pt, Cm, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml.ns import qn
from docx.oxml import OxmlElement
from acommon import cls
BASE = os.environ.get("PROJECT_ROOT", os.getcwd()); ENT = os.path.join(BASE, "Entrega_final_turkesterona_rato_prostata"); FIG = os.environ.get("FIG_PNG_DIR", os.path.join(BASE, "figpng")); RT = os.path.join(BASE, "Reactome_turkesterona_prostata", "Tabelas")
top = pd.read_csv(os.path.join(BASE, "03_Rede_Reactome", "top25_targets_annotated.csv")); top = top[(top.compound == "TUR") & (top.species == "Rattus_norvegicus")].sort_values("rank")
red = pd.read_csv(os.path.join(BASE, "08_Material_suplementar", "TabS_redocking_validacao.csv"))
dk = pd.read_csv(os.path.join(BASE, "04_Docking", "resumo_docking_por_receptor.csv"))
md = pd.read_csv(os.path.join(BASE, "05_Dinamica_molecular", "resumo_dinamica_molecular.csv")); md = md[md.sistema.isin(["AR_DHT", "AR_TUR_forcada"])]
t25 = pd.read_csv(os.path.join(RT, "reactome_rato_TUR_Top25_todas_as_vias.csv")); sig = t25[t25.significant].sort_values("fdr")
pan = pd.read_csv(os.path.join(RT, "painel_vias_androgenio_prostata.csv")); rob = pd.read_csv(os.path.join(RT, "robustez_sem_receptores.csv"))
adm = pd.read_csv(os.path.join(BASE, "01_ADMET", "ADMETlab3_resultado_original_20E_TUR.csv")).set_index("parameter")["turkesterone"]

def f(x, n=2): return "–" if pd.isna(x) else f"{x:.{n}f}".replace("-", "−")
def sci(x):
    if pd.isna(x): return "–"
    if x >= 0.001: return f"{x:.3f}"
    m, e = f"{x:.1e}".split("e"); return f"{m} × 10{str(int(e)).translate(str.maketrans('-0123456789', '⁻⁰¹²³⁴⁵⁶⁷⁸⁹'))}"

doc = Document()
for s in doc.sections: s.page_width, s.page_height = Cm(21), Cm(29.7); s.left_margin = s.right_margin = Cm(2.0); s.top_margin = s.bottom_margin = Cm(1.8)
st = doc.styles["Normal"]; st.font.name = "Calibri"; st.font.size = Pt(10); st.element.rPr.rFonts.set(qn("w:eastAsia"), "Calibri"); st.paragraph_format.space_after = Pt(4)
def shade(cell, hexcol):
    tcPr = cell._tc.get_or_add_tcPr(); sh = OxmlElement("w:shd"); sh.set(qn("w:val"), "clear"); sh.set(qn("w:color"), "auto"); sh.set(qn("w:fill"), hexcol); tcPr.append(sh)
def pagebreak(): doc.add_page_break()
def title_legend(label, title, legend, above=False):
    p = doc.add_paragraph(); r = p.add_run(f"{label}. "); r.bold = True; r.font.size = Pt(10.5); r2 = p.add_run(title); r2.bold = True; r2.font.size = Pt(10.5)
    p.paragraph_format.keep_with_next = above; p.paragraph_format.space_before = Pt(6)
    if legend:
        q = doc.add_paragraph(); rr = q.add_run(legend); rr.font.size = Pt(9); q.paragraph_format.space_after = Pt(8)
def figure(n, name, title, legend, width):
    doc.add_picture(os.path.join(FIG, name), width=Cm(width)); doc.paragraphs[-1].alignment = WD_ALIGN_PARAGRAPH.CENTER
    title_legend(f"Figure {n}", title, legend)
def table(n, title, header, rows, widths, note=None, font=8.5):
    title_legend(f"Table {n}", title, None, above=True)
    t = doc.add_table(rows=1, cols=len(header)); t.style = "Table Grid"; t.alignment = 1
    for j, h in enumerate(header):
        c = t.rows[0].cells[j]; c.text = ""; r = c.paragraphs[0].add_run(h); r.bold = True; r.font.size = Pt(font); r.font.color.rgb = RGBColor(255, 255, 255); shade(c, "2F6AA3"); c.paragraphs[0].paragraph_format.space_after = Pt(1)
    for k, row in enumerate(rows):
        cells = t.add_row().cells
        for j, v in enumerate(row):
            cells[j].text = ""; r = cells[j].paragraphs[0].add_run(str(v)); r.font.size = Pt(font); cells[j].paragraphs[0].paragraph_format.space_after = Pt(1)
            if k % 2 == 1: shade(cells[j], "EEF3F8")
    for row in t.rows:
        for j, w in enumerate(widths): row.cells[j].width = Cm(w)
    if note:
        q = doc.add_paragraph(); rr = q.add_run(note); rr.font.size = Pt(8.5); rr.italic = True; q.paragraph_format.space_before = Pt(3); q.paragraph_format.space_after = Pt(10)

# ------------------------------------------------------------------ capa
h = doc.add_paragraph(); r = h.add_run("Figures and Tables"); r.bold = True; r.font.size = Pt(20); r.font.color.rgb = RGBColor.from_string("1F3A5F")
doc.add_paragraph("In silico analysis of turkesterone in the rat, with focus on the prostate: target prediction, network, Reactome pathways, docking and molecular dynamics.").runs[0].italic = True
doc.add_paragraph("Only turkesterone and only rat (Rattus norvegicus) predictions are shown. For docking, structures that exist only as mouse (M) or human (H) orthologues are labelled; R = rat. Figures are provided at 600 dpi (PNG, PDF, TIFF) in the Figuras folder; all tables are derived from files in the project folders. Prediction probabilities and docking scores are model outputs, not measurements.").runs[0].font.size = Pt(9)
p = doc.add_paragraph(); p.add_run("Contents. ").bold = True
p.add_run("Figures 1–8: (1) targets and network; (2) top targets and prostate association; (3) Reactome pathways and genes; (4) androgen/steroid pathways, robustness and axis ranks; (5) redocking validation and pocket conservation; (6) docking; (7) docking poses; (8) molecular dynamics. Tables 1–8: (1) ADMET; (2) predicted targets; (3) significant Reactome pathways; (4) androgen/steroid pathway panel; (5) receptor-removal test; (6) redocking; (7) docking; (8) molecular dynamics.")
for r_ in p.runs: r_.font.size = Pt(9)

# ------------------------------------------------------------------ figuras
LEG = [
 ("Fig1_alvos_rede_rato.png", "Predicted targets of turkesterone in rat and STRING network of the top 25.", 
  "(A) Top 25 SwissTargetPrediction targets (rat, 25/11/2026). Bar = prediction probability; coloured chip = protein class (assigned from the target name); bold = target used in docking. BPH and PCa columns = Open Targets association score (0–1; colour scale at the bottom) of the gene with benign prostatic hyperplasia and prostate carcinoma; the human orthologue was matched by gene symbol, and scores below 0.1 are not printed. (B) STRING network of the 25 targets (score ≥ 0.40): node size = probability, black ring = docked target, edge width = STRING score. Six of 25 targets have no link at this threshold. Probabilities are low (maximum 0.106) and are model outputs, not binding data.", 15.0),
 ("Fig2_top10_e_associacao_prostata.png", "Highest-ranked targets and their association with the prostate.",
  "(A) Ten targets with the highest SwissTargetPrediction probability; colour = protein class; bold = docked target. (B) Probability (log scale) against the Open Targets association with prostate carcinoma for the 25 targets; point size = association with benign prostatic hyperplasia. Ar is the only target high on both axes. (C) Fraction of genes with an Open Targets association ≥ 0.30 (prostate carcinoma) or ≥ 0.10 (benign prostatic hyperplasia) among the top 25 targets, the targets ranked 26–60 and the proteome (about 20,000 genes). Top 25 versus proteome: hypergeometric test (p = 0.017 and 0.039); top 25 versus ranks 26–60: Fisher's exact test (p = 0.61 and 0.51), i.e. the enrichment is not specific to the highest-ranked targets.", 15.0),
 ("Fig3_reactome_vias_x_genes_prostata.png", "Significant Reactome pathways for the rat targets of turkesterone (top 25) and the genes behind them.",
  "Reactome Analysis Service (release 98), species Rattus norvegicus, interactors off, no projection to human. Rows = the 14 pathways with FDR ≤ 0.05 (Benjamini–Hochberg), grouped by top-level Reactome category. Dot = −log10 FDR; number inside the dot = query genes found in the pathway; dotted line = FDR 0.05. Matrix: filled cell = gene belongs to the pathway; cell colour = Open Targets association of the gene with prostate carcinoma (0–1); grey dot = gene not in the pathway; bold = docked target. Pathways within a category (e.g. the three SUMOylation entries, HSP90 cycle and the two cellular-response entries) share the same genes and are not independent.", 15.5),
 ("Fig4_reactome_androgenio_robustez_eixo.png", "Androgen- and steroid-related pathways, robustness of the nuclear-receptor signal and rank of androgen-axis genes.",
  "(A) Selected androgen- and steroid-related Reactome pathways hit by the top 25 and top 50 predicted targets. Box = genes found / genes in the pathway; filled = FDR ≤ 0.05 (darker = smaller FDR); open = hit but not significant; – = no hit. “Androgen biosynthesis” appears only with 50 targets (Cyp17a1, Hsd17b3, Srd5a1 at ranks 33, 36, 42). (B) −log10 FDR of “Nuclear Receptor transcription pathway” after removing the listed receptors from the top 25 (grey = not significant; dotted line = FDR 0.05; number = query genes in the pathway). (C) Rank of the androgen-axis genes in the rat SwissTargetPrediction list; hollow = not among the listed predictions; dotted lines = K = 10, 25, 50; bold = docked target.", 15.5),
 ("Fig5_validacao_redocking_e_bolso.png", "Validation of the docking protocol and conservation of the binding pockets in rat.",
  "(A) Redocking of the co-crystallised ligand with AutoDock Vina 1.2.7 (exhaustiveness 32; mean ± SD of five seeds); dashed line = 2.0 Å criterion; green = validated, red = not validated (both PPARG structures, so no valid negative control is available). For Nr3c2 the RMSD was recomputed pairing atoms by element. (B) Orthosteric-pocket residues (any atom within 4.5 Å of the crystal ligand) that are identical in the rat orthologue, as identical / pocket residues; the rat AR structure (1I37) is the reference (hatched). Structure species in brackets: R = rat, M = mouse, H = human orthologue; no rat structure with a ligand in the site was available for most receptors.", 14.2),
 ("Fig6_docking_Vina_Vinardo.png", "Docking of turkesterone, DHT and testosterone, and check with a second scoring function.",
  "(A) Vina: best mode inside the orthosteric site (kcal mol⁻¹; darker = more negative; ± = SD of five seeds; – = no sampled mode occupied the site). Scores are comparable only within the same receptor, and differences below 2–3 kcal mol⁻¹ should not be interpreted. TUR = turkesterone, DHT = dihydrotestosterone, TES = testosterone. (B) Percentage of modes inside the site. (C) Vinardo scoring check for five receptors (best mode in the site; three seeds). (D) Percentage of turkesterone modes inside the site with Vina (filled) and Vinardo (open); with Vinardo, HSD11B1, CYP17A1 and SHBG fall to 31%, 10% and 38%, and AR and ERβ remain at 0%. R = rat, M = mouse, H = human orthologue structure; green labels = redocking validated, red = not validated. For CYP19A1 Vina returned only 13 modes (5 in the site, best −0.75 kcal mol⁻¹), so its percentage rests on a very small number of modes and the scores do not indicate binding.", 14.6),
 ("Fig7_poses_docking_rato.png", "Docking poses of turkesterone against the crystallographic ligand.",
  "Turkesterone (orange sticks) and co-crystallised ligand (grey) in (A) the rat androgen receptor (1I37; crystal ligand DHT) and (B) the mouse HSD11B1 (1Y5R; crystal ligand corticosterone). Best Vina mode in the orthosteric site; for AR no mode occupies the site, so the best mode anywhere in the box is shown (−6.0 kcal mol⁻¹). Pocket residues are coloured by type (hydrophobic, polar, positive, negative). Left: binding site with pocket surface; right: close-up.", 14.5),
 ("Fig8_dinamica_molecular_AR_rato.png", "Pilot molecular dynamics of the rat androgen receptor.",
  "OpenMM 8.6.1, explicit TIP3P solvent, ff14SB and OpenFF Sage 2.2.1. Ligand RMSD, ligand centre-of-mass (COM) shift and Cα RMSD over time. (A) AR + DHT (crystal pose, control; two replicates of 10 ns). (B) AR + turkesterone (forced pose, obtained by aligning the steroid core to DHT because no docking mode occupies the site; exploratory; one replicate of 5 ns; grey = not simulated). Dashed red lines = stability criteria fixed beforehand (ligand RMSD ≤ 2.5 Å; COM shift ≤ 5 Å). Numbers above the panels = mean over the second half of each trajectory (replicate 1 / replicate 2). Simulations are short and do not measure affinity.", 15.5),
]
for i, (name, title, legend, w) in enumerate(LEG, 1):
    pagebreak(); figure(i, name, title, legend, w)

# ------------------------------------------------------------------ tabelas
pagebreak()
pv = lambda k: adm[k] if k in adm.index else "–"
table(1, "Predicted ADMET properties of turkesterone (ADMETlab 3.0).", ["Property", "Value", "Interpretation"], [
 ["Molecular weight", "496.3 g/mol", "Large"],
 ["TPSA", "158.68 Å²", "Above ~140 Å²: limited membrane permeation"],
 ["logP / QED", "0.884 / 0.295", "Very polar; low drug-likeness"],
 ["Caco-2 permeability", "−4.782", "Low; P-glycoprotein substrate"],
 ["Drug-induced nephrotoxicity", f(float(pv('Drug-induced Nephrotoxicity')), 3), "Model probability, not measured"],
 ["Genotoxicity", f(float(pv('Genotoxicity')), 3), "Model probability, not measured"],
 ["Carcinogenicity", f(float(pv('Carcinogenicity')), 3), "Model probability, not measured"],
 ["NR-AR / NR-ER", "negative / positive", "No androgen-receptor activity predicted; estrogen-receptor activity predicted"],
], [5.0, 3.6, 8.4], "Probabilities from a machine-learning model (ADMETlab 3.0). They say nothing about tissue exposure of the prostate.")

rows = [[int(r["rank"]), r.gene, r.target, f(r.probability, 3), cls(r.gene), f(r.OT_BPH), f(r.OT_prostate_cancer)] for _, r in top.iterrows()]
table(2, "Top 25 predicted targets of turkesterone in rat (SwissTargetPrediction).", ["Rank", "Gene", "Target", "Probability", "Class", "OT BPH", "OT PCa"], rows, [1.1, 1.8, 6.6, 1.9, 2.4, 1.5, 1.5],
      "OT = Open Targets association score (0–1) with benign prostatic hyperplasia (BPH) or prostate carcinoma (PCa), matched to the human orthologue by gene symbol. Protein class assigned from the target name. Prediction date 25/11/2026.", font=8)

rows = [[r.pathway, r.top_level, f"{int(r.found)}/{int(r.total)}", sci(r.fdr), r.genes_found.replace(";", ", ")] for r in sig.itertuples()]
table(3, "Reactome pathways significantly enriched among the top 25 predicted targets (rat).", ["Pathway", "Top-level category", "Genes", "FDR", "Genes found"], rows, [5.0, 3.2, 1.3, 2.0, 5.5],
      "Reactome Analysis Service, species Rattus norvegicus, no interactors, no projection to human; FDR = Benjamini–Hochberg; Genes = found/total in the pathway. 118 pathways had at least one hit (all in the folder “Tabelas Reactome”).", font=8)

rows = []
for r in pan.itertuples():
    def c(K):
        fo, to, q = getattr(r, f"found_{K}"), getattr(r, f"total_{K}"), getattr(r, f"fdr_{K}")
        return "no hit" if fo == 0 else f"{int(fo)}/{int(to)}; {sci(q)}{'' if q <= 0.05 else ' (ns)'}"
    rows.append([r.via, c(25), c(50), str(r.genes_50).replace(";", ", ")])
table(4, "Androgen- and steroid-related Reactome pathways with 25 and 50 predicted targets.", ["Pathway", "Top 25: genes; FDR", "Top 50: genes; FDR", "Genes hit (top 50)"], rows, [4.8, 3.4, 3.6, 5.2],
      "ns = not significant (FDR > 0.05). Cyp17a1, Hsd17b3 and Srd5a1 rank 33, 36 and 42 in the list, with probability below 0.001.", font=8)

names = {"Todos os 25 alvos": "All 25 targets", "Sem o Ar": "Without Ar", "Sem Ar e Pgr": "Without Ar, Pgr", "Sem Ar, Pgr, Nr3c1, Nr3c2": "Without Ar, Pgr, Nr3c1, Nr3c2", "Sem Ar, Pgr, Nr3c1 e Nr3c2": "Without Ar, Pgr, Nr3c1, Nr3c2", "Sem os 4 e sem Nr4a2": "Without Ar, Pgr, Nr3c1, Nr3c2, Nr4a2"}
rows = [[names.get(r.cenario, r.cenario), int(r.alvos), int(r.NR_encontrados), sci(r.NR_fdr), int(r.vias_significativas), r.melhor_via, sci(r.melhor_fdr)] for r in rob.itertuples()]
table(5, "Robustness of the nuclear-receptor signal to removal of receptors from the target list.", ["Scenario", "Targets", "Genes in NR pathway", "NR pathway FDR", "Significant pathways", "Best pathway", "Best FDR"], rows, [3.4, 1.4, 1.9, 2.2, 2.0, 4.0, 2.0],
      "NR = “Nuclear Receptor transcription pathway”. The last scenario also removes Nr4a2. The signal survives removal of Ar but not of the steroid-receptor family.", font=8)

pk = pd.read_csv(os.path.join(BASE, "codigo", "docking", "estudos", "ecdisteroides_dht_prostata", "results", "pocket_conservation.csv")).set_index("gene")
def pkt(g):
    p = pk.loc[g]; return "rat structure" if str(p.n_identical) == "n.a." else f"{int(p.n_identical)}/{int(p.n_pocket)} ({float(p.pct_identical):.0f}%)"
rows = [[r.gene, r.pdb, r.species, r.ref_name, f"{r.rmsd_top_mean:.2f} ± {r.rmsd_top_sd:.2f}", "yes" if r.passes else "no", pkt(r.gene)] for r in red.itertuples()]
table(6, "Redocking validation of the docking protocol and pocket identity with the rat protein.", ["Gene", "PDB", "Structure species", "Co-crystallised ligand", "RMSD (Å, mean ± SD)", "Passes (≤ 2.0 Å)", "Pocket identical to rat"], rows, [1.7, 1.2, 3.1, 3.7, 2.4, 1.8, 3.1],
      "Five Vina seeds per structure; RMSD by symmetry-corrected matching (obrms); for Nr3c2 the value was recomputed pairing atoms by element because the reference ligand failed the standard method. Both PPARG structures failed, so no valid negative control is available.", font=8)

rows = [[r.gene, r.pdb, f"{r.TUR_pct_modes_in_site:.0f}%", f(r.TUR_best_in_site), f"{r.DHT_pct_modes_in_site:.0f}%", f(r.DHT_best_in_site), f(r.TES_best_in_site), f(r.ref_best)] for r in dk.itertuples()]
table(7, "Docking of turkesterone, DHT and testosterone in the orthosteric sites (AutoDock Vina).", ["Gene", "PDB", "TUR: modes in site", "TUR: best score", "DHT: modes in site", "DHT: best score", "TES: best score", "Co-cryst. ligand: score"], rows, [1.9, 1.3, 2.1, 2.0, 2.1, 2.0, 2.0, 2.2],
      "Scores in kcal mol⁻¹ (more negative = better); – = no sampled mode occupied the site. Scores are comparable only within the same receptor and differences below 2–3 kcal mol⁻¹ should not be interpreted. CYP19A1: only 13 modes were returned, 5 in the site (best −0.75 kcal mol⁻¹). Structure species: Ar 1I37 and Ar-2QPY are rat and mouse; Hsd11b1 and Nr3c1 are mouse; all others are human orthologues.", font=8)

lab = {"AR_DHT": "AR + DHT (crystal pose)", "AR_TUR_forcada": "AR + turkesterone (forced pose)"}
rows = [[lab[r.sistema], r.replica.replace("rep", "replicate "), f"{r.ns:.0f}", f(r.rmsd_lig_mean), f(r.disp_max), f(r.rmsd_ca_mean), f(r.hbonds_mean), f(r.contacts_mean, 0), f(r.dG_mmgbsa_kcal, 1)] for r in md.itertuples()]
table(8, "Summary of the molecular dynamics simulations of the rat androgen receptor.", ["System", "Replicate", "ns", "Ligand RMSD (Å)", "Max COM shift (Å)", "Cα RMSD (Å)", "H-bonds", "Contacts", "MM/GBSA (kcal mol⁻¹)"], rows, [4.0, 1.7, 0.9, 1.7, 1.8, 1.6, 1.4, 1.6, 2.3],
      "Ligand RMSD, Cα RMSD, hydrogen bonds and contacts are means over the second half of each trajectory (the window used for the stability criteria); maximum COM shift is over the whole trajectory. MM/GBSA (GBn2, no entropy) is larger for turkesterone mainly because the molecule is larger and cannot be compared with DHT. Short, exploratory simulations.", font=8)

md_txt = "# Figure legends (final version, 14/12/2026)\n\nFull legends with titles, plus all tables, are in `figure and tables.docx`. Only turkesterone and only rat predictions are drawn; M = mouse and H = human orthologue structures are labelled in the docking figures.\n\n" + "\n\n".join(f"**Figure {i}. {ti}** {le}" for i, (nm, ti, le, w_) in enumerate(LEG, 1)) + "\n"
out = os.path.join(ENT, "figure and tables.docx"); doc.save(out); print("salvo", out)
