# -*- coding: utf-8 -*-
"""Relatorio curto da analise de Reactome (turkesterona, rato, prostata). Pasta propria."""
import os
HERE = os.path.dirname(os.path.abspath(__file__))
import os, sys
import numpy as np, pandas as pd
from docx import Document
from docx.shared import Pt, Cm, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml.ns import qn
from docx.oxml import OxmlElement

BASE = os.environ.get("PROJECT_ROOT", os.getcwd()); ROOT = os.path.join(BASE, "Reactome_turkesterona_prostata"); TAB = os.path.join(ROOT, "Tabelas"); FIG = os.path.join(ROOT, "Figuras")
pan = pd.read_csv(os.path.join(TAB, "painel_vias_androgenio_prostata.csv"))
enr = pd.read_csv(os.path.join(TAB, "enriquecimento_genes_prostata.csv"))
rob = pd.read_csv(os.path.join(TAB, "robustez_sem_receptores.csv"))
t25 = pd.read_csv(os.path.join(TAB, "reactome_rato_TUR_Top25_todas_as_vias.csv")); t50 = pd.read_csv(os.path.join(TAB, "reactome_rato_TUR_Top50_todas_as_vias.csv"))
def c(x, n=2): return f"{x:.{n}f}".replace(".", ",")
def sci(x):
    m, e = f"{x:.1e}".split("e"); return f"{c(float(m),1)} × 10{str(int(e)).translate(str.maketrans('-0123456789', '⁻⁰¹²³⁴⁵⁶⁷⁸⁹'))}"

doc = Document()
st = doc.styles["Normal"]; st.font.name = "Calibri"; st.font.size = Pt(11); st.element.rPr.rFonts.set(qn("w:eastAsia"), "Calibri")
st.paragraph_format.space_after = Pt(6); st.paragraph_format.line_spacing = 1.12
for s in doc.sections: s.left_margin = s.right_margin = Cm(2.3); s.top_margin = s.bottom_margin = Cm(2.2)
for name, size, col in (("Heading 1", 16, "1F3A5F"), ("Heading 2", 13, "2F6AA3"), ("Title", 24, "1F3A5F")):
    h = doc.styles[name]; h.font.name = "Calibri"; h.font.size = Pt(size); h.font.color.rgb = RGBColor.from_string(col); h.font.bold = True; h.element.rPr.rFonts.set(qn("w:eastAsia"), "Calibri")
def H(t, lv=1): doc.add_heading(t, level=lv)
def P(t="", italic=False, size=None, after=None):
    p = doc.add_paragraph(); r = p.add_run(t); r.italic = italic
    if size: r.font.size = Pt(size)
    if after is not None: p.paragraph_format.space_after = Pt(after)
    return p
def B(items):
    for t in items:
        p = doc.add_paragraph(style="List Bullet"); p.paragraph_format.space_after = Pt(3)
        if isinstance(t, tuple): r = p.add_run(t[0]); r.bold = True; p.add_run(t[1])
        else: p.add_run(t)
def shade(cell, hexcol):
    tcPr = cell._tc.get_or_add_tcPr(); sh = OxmlElement("w:shd"); sh.set(qn("w:val"), "clear"); sh.set(qn("w:color"), "auto"); sh.set(qn("w:fill"), hexcol); tcPr.append(sh)
def table(header, rows, widths=None, font=9.5):
    t = doc.add_table(rows=1, cols=len(header)); t.style = "Table Grid"; t.alignment = 1
    for j, h in enumerate(header):
        cell = t.rows[0].cells[j]; cell.text = ""; r = cell.paragraphs[0].add_run(h); r.bold = True; r.font.size = Pt(font); r.font.color.rgb = RGBColor(255, 255, 255); shade(cell, "2F6AA3")
    for k, row in enumerate(rows):
        cells = t.add_row().cells
        for j, v in enumerate(row):
            cells[j].text = ""; r = cells[j].paragraphs[0].add_run(str(v)); r.font.size = Pt(font); cells[j].paragraphs[0].paragraph_format.space_after = Pt(2)
            if k % 2 == 1: shade(cells[j], "EEF3F8")
    if widths:
        for row in t.rows:
            for j, w in enumerate(widths): row.cells[j].width = Cm(w)
    doc.add_paragraph().paragraph_format.space_after = Pt(2)
def figure(name, caption, width=16.0):
    doc.add_picture(os.path.join(FIG, name), width=Cm(width)); doc.paragraphs[-1].alignment = WD_ALIGN_PARAGRAPH.CENTER
    p = doc.add_paragraph(); r = p.add_run(caption); r.italic = True; r.font.size = Pt(9.5); p.paragraph_format.space_after = Pt(10)
def callout(text):
    t = doc.add_table(rows=1, cols=1); t.style = "Table Grid"; cell = t.rows[0].cells[0]; shade(cell, "F3F6FA"); cell.text = ""
    r = cell.paragraphs[0].add_run(text); r.font.size = Pt(10.5); doc.add_paragraph().paragraph_format.space_after = Pt(2)

e0, e1 = enr.iloc[0], enr.iloc[1]
doc.add_heading("Reactome da turkesterona no rato, com foco na próstata", 0)
P("Análise separada, só com a turkesterona em rato · 14 de dezembro de 2026 · Reactome versão 98", italic=True, size=11, after=14)

H("1. Em poucas palavras")
P("O Reactome é um catálogo de vias biológicas. A pergunta aqui é simples: os alvos que o programa de previsão aponta para a turkesterona no rato se concentram em alguma via? E essa via tem a ver com a próstata? A resposta tem quatro partes:")
B([
 ("Há um tema claro, e ele é de receptores de esteroides. ", f"Com os 25 alvos mais prováveis, 14 vias ficam significativas, e a mais forte é a transcrição por receptores nucleares (5 genes: Ar, Nr3c1, Nr3c2, Nr4a2 e Pgr; FDR de {sci(t25.loc[t25.pathway=='Nuclear Receptor transcription pathway','fdr'].iloc[0])}). SUMOilação de receptores e o ciclo de HSP90 dos receptores de esteroides vêm junto."),
 ("As vias que são de próstata em sentido estrito aparecem fracas. ", "A via que liga o AR aos genes KLK2 e KLK3 (o PSA) só tem o Ar (1 de 39 genes, não significativa). A via de biossíntese de androgênios só aparece se olharmos os 50 primeiros alvos, com Cyp17a1, Hsd17b3 e Srd5a1, que na lista estão em 33º, 36º e 42º."),
 ("O sinal é da família de receptores, não do AR sozinho. ", "Tirando o Ar da lista a via continua significativa; tirando o Ar e o Pgr fica no limite; tirando também Nr3c1 e Nr3c2, desaparece."),
 ("A associação com a próstata existe, mas não é específica da turkesterona. ", f"Quatro dos 25 alvos (16%) têm associação alta com câncer de próstata, contra 4% no proteoma inteiro. Só que as posições 26 a 60 da mesma lista têm praticamente o mesmo (15%). Ou seja, o enriquecimento vem do tipo de proteína que esse programa costuma prever, e não de algo próprio dessa molécula."),
])
callout("Para ler junto com o in vivo: o Reactome dá um tema (sinalização por receptores nucleares de esteroides), mas não um mecanismo específico da próstata, e as probabilidades por trás dele são baixas (máximo de 0,106). Um in vivo sem efeito não contradiz isso.")

H("2. Como foi feito")
B([
 "Alvos: os 25 mais prováveis do SwissTargetPrediction no rato (como nas figuras anteriores) e, como teste de sensibilidade, os 50 primeiros.",
 "Reactome Analysis Service, espécie rato, sem interatores e sem projeção para humano; significativo = FDR ≤ 0,05. Guardamos todas as vias com pelo menos um acerto (118 com 25 alvos; 233 com 50), e não só as significativas.",
 "Cada via recebeu a categoria de topo da hierarquia do Reactome (por exemplo, Expressão gênica, Metabolismo, Resposta celular a estímulos).",
 "Associação com a próstata: pontuação do Open Targets (0 a 1) com câncer de próstata e hiperplasia prostática, pelo símbolo do gene.",
 "Dois testes extras: se os alvos previstos têm mais genes ligados à próstata do que o esperado, e se o sinal sobrevive sem o AR e sem os outros receptores de esteroides.",
])

H("3. O que encontramos")
H("3.1 Vias e genes, com a cor da próstata", 2)
P("A Figura 1 mostra cada via significativa e os genes que a sustentam. A cor de cada gene é a sua associação com câncer de próstata. O Ar (0,84) é o único muito escuro; Nr3c1 (0,41) e Pgr (0,34) vêm depois; o resto está perto de zero. As vias de receptores de prostanoides e de tráfego de receptores AMPA, por exemplo, não têm nenhum gene de próstata.")
figure("ReactomeR1_vias_x_genes_prostata.png", "Figura 1. Vias significativas do Reactome (rato, 25 alvos) e os genes de cada uma. Cor da célula = associação do gene com câncer de próstata (Open Targets).", 16.2)

H("3.2 O que o Reactome diz sobre androgênios e esteroides", 2)
rows = []
for r in pan.itertuples():
    def cell_(K):
        f = getattr(r, f"found_{K}"); t = getattr(r, f"total_{K}"); q = getattr(r, f"fdr_{K}")
        return "sem acerto" if f == 0 else f"{int(f)}/{int(t)} (FDR {sci(q) if q < 0.001 else c(q,3)}){'' if q <= 0.05 else ' ns'}"
    rows.append([r.via, cell_(25), cell_(50)])
table(["Via", "25 alvos", "50 alvos"], rows, widths=[6.4, 5.0, 5.0], font=9)
P("ns = não significativa. Os números são genes encontrados / genes da via. Com 50 alvos entram mais genes de esteroides (Cyp17a1, Hsd17b3, Srd5a1, Dhcr7, Lss, Sqle...) e o enriquecimento de 'Metabolismo de esteroides' sobe de 4/282 para 11/282, mas essas posições têm probabilidade inferior a 0,001, então o ganho é de volume e não de confiança.", italic=True, size=9.5)

H("3.3 Os genes de próstata são mais frequentes do que o acaso?", 2)
P(f"Sim, em relação ao proteoma, não em relação ao resto da própria lista. Entre os 25 alvos, {int(e0.acertos_top25)} genes têm associação ≥ 0,30 com câncer de próstata ({', '.join(e0.genes_top25.split(';'))}), contra {c(e0.esperado_proteoma,1)} esperado no proteoma (p = {c(e0.p_hipergeometrico_proteoma,3)}). Para hiperplasia prostática (≥ 0,10) são {int(e1.acertos_top25)} ({', '.join(e1.genes_top25.split(';'))}) contra {c(e1.esperado_proteoma,1)} esperado (p = {c(e1.p_hipergeometrico_proteoma,3)}). Mas as posições 26 a 60 têm {c(100*e0.fracao_26_60,0)}% de genes de câncer de próstata, quase igual aos {c(100*e0.fracao_top25,0)}% do topo (p = {c(e0.p_fisher_top25_vs_26_60,2)}). O proteoma é uma comparação favorável demais, porque o programa só prevê proteínas com ligantes conhecidos, e essas já são mais estudadas e mais ligadas a doença.")
H("3.4 O sinal sobrevive sem o AR?", 2)
P("Sobrevive, mas enfraquece à medida que tiramos receptores (Figura 2C):")
table(["Cenário", "Alvos", "Genes na via", "FDR da via de receptores nucleares"], [[r.cenario, int(r.alvos), int(r.NR_encontrados), "–" if pd.isna(r.NR_fdr) else sci(r.NR_fdr)] for r in rob.itertuples()], widths=[6.4, 1.6, 2.6, 5.8], font=9)
figure("ReactomeR2_painel_androgenio_e_enriquecimento.png", "Figura 2. (A) Vias de androgênio e esteroides com 25 e 50 alvos. (B) Fração de genes associados à próstata entre os alvos previstos, nas posições 26–60 e no proteoma. (C) Via de receptores nucleares depois de retirar receptores da lista.", 15.8)

H("4. O que dá e o que não dá para dizer")
B([
 ("Dá para dizer: ", "os alvos previstos da turkesterona no rato se concentram em sinalização por receptores nucleares de esteroides, e isso não depende do corte (25 ou 50) nem do AR sozinho."),
 ("Dá para dizer: ", "nenhuma via de próstata em sentido estrito (genes do PSA, biossíntese de androgênios) é enriquecida com os 25 alvos principais."),
 ("Não dá para dizer: ", "que a turkesterona ativa ou inibe essas vias. O Reactome só mostra que os alvos previstos estão nelas; o sentido do efeito não vem daí."),
 ("Não dá para dizer: ", "que o enriquecimento prostático é uma característica da molécula, pelo resultado da comparação com as posições 26–60."),
])

H("5. Limites")
B([
 "As vias de rato no Reactome são inferidas a partir das humanas por ortologia, e a associação com a próstata vem de dados humanos, combinada com o rato pelo nome do gene.",
 "O fundo do teste (cerca de 20 mil genes) é aproximado. O resultado frente às posições 26 a 60 é o mais justo, e ele mostra ausência de especificidade.",
 "As probabilidades do STP são baixas, e vias enriquecidas a partir de uma lista de baixa confiança continuam sendo hipótese.",
 "Não há análise restrita ao tecido da próstata: nem expressão dos genes na próstata do rato, nem exposição do tecido à molécula.",
])

H("6. Arquivos")
B([
 "Figuras (PNG, PDF e TIFF a 600 dpi): Figuras/ · Legendas: Legendas_figuras.md.",
 "Tabelas: todas as vias com acerto (25 e 50 alvos), painel de androgênio/esteroides, matriz gene × via, teste de enriquecimento prostático e teste sem receptores, em Tabelas/.",
 "Scripts: codigo/reactome_prostata (analise.py, sem_receptores.py, figuras.py, relatorio_reactome.py). As figuras e o relatório anteriores não foram alterados.",
])
out = os.path.join(ROOT, "RELATORIO_Reactome_turkesterona_prostata.docx"); doc.save(out); print("salvo", out)
