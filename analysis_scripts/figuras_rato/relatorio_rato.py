# -*- coding: utf-8 -*-
"""Relatorio em linguagem direta: turkesterona, rato, prostata. Gera o .docx na pasta Entrega_turquesterona_rato_prostata."""
import os
HERE = os.path.dirname(os.path.abspath(__file__))
import os
import numpy as np, pandas as pd
from docx import Document
from docx.shared import Pt, Cm, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml.ns import qn
from docx.oxml import OxmlElement

BASE = os.environ.get("PROJECT_ROOT", os.getcwd())
ENT = os.path.join(BASE, "Entrega_turquesterona_rato_prostata"); FIG = os.path.join(ENT, "Figuras")
R3, DK, SUP = (os.path.join(BASE, d) for d in ("03_Rede_Reactome", "04_Docking", "08_Material_suplementar"))

res = pd.read_csv(os.path.join(DK, "resumo_docking_por_receptor.csv")).set_index("gene")
red = pd.read_csv(os.path.join(SUP, "TabS_redocking_validacao.csv")).set_index("gene")
adm = pd.read_csv(os.path.join(BASE, "01_ADMET", "ADMETlab3_resultado_original_20E_TUR.csv")).set_index("parameter")["turkesterone"]
adm = adm.apply(lambda v: float(v) if str(v).replace(".", "", 1).replace("-", "", 1).isdigit() else v)
sens = pd.read_csv(os.path.join(R3, "sensibilidade_topK_rato_TUR.csv"))
md = pd.read_csv(os.path.join(BASE, "05_Dinamica_molecular", "resumo_dinamica_molecular.csv"))

def c(x, n=2): return (f"{x:.{n}f}").replace(".", ",")

doc = Document()
st = doc.styles["Normal"]; st.font.name = "Calibri"; st.font.size = Pt(11)
st.element.rPr.rFonts.set(qn("w:eastAsia"), "Calibri")
st.paragraph_format.space_after = Pt(6); st.paragraph_format.line_spacing = 1.12
for s in doc.sections: s.left_margin = s.right_margin = Cm(2.3); s.top_margin = s.bottom_margin = Cm(2.2)
for name, size, col in (("Heading 1", 16, "1F3A5F"), ("Heading 2", 13, "2F6AA3"), ("Title", 24, "1F3A5F")):
    h = doc.styles[name]; h.font.name = "Calibri"; h.font.size = Pt(size); h.font.color.rgb = RGBColor.from_string(col); h.font.bold = True
    h.element.rPr.rFonts.set(qn("w:eastAsia"), "Calibri")

def H(t, lv=1): return doc.add_heading(t, level=lv)
def P(t="", bold=False, italic=False, size=None, after=None):
    p = doc.add_paragraph(); r = p.add_run(t); r.bold = bold; r.italic = italic
    if size: r.font.size = Pt(size)
    if after is not None: p.paragraph_format.space_after = Pt(after)
    return p
def RICH(parts):
    p = doc.add_paragraph()
    for t, b in parts:
        r = p.add_run(t); r.bold = b
    return p
def B(items):
    for t in items:
        p = doc.add_paragraph(style="List Bullet"); p.paragraph_format.space_after = Pt(3)
        if isinstance(t, tuple):
            r = p.add_run(t[0]); r.bold = True; p.add_run(t[1])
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
            cells[j].text = ""; r = cells[j].paragraphs[0].add_run(str(v)); r.font.size = Pt(font)
            cells[j].paragraphs[0].paragraph_format.space_after = Pt(2)
            if k % 2 == 1: shade(cells[j], "EEF3F8")
    if widths:
        for row in t.rows:
            for j, w in enumerate(widths): row.cells[j].width = Cm(w)
    doc.add_paragraph().paragraph_format.space_after = Pt(2)
def figure(name, caption, width=16.2):
    doc.add_picture(os.path.join(FIG, name), width=Cm(width)); doc.paragraphs[-1].alignment = WD_ALIGN_PARAGRAPH.CENTER
    p = doc.add_paragraph(); r = p.add_run(caption); r.italic = True; r.font.size = Pt(9.5); p.paragraph_format.space_after = Pt(10)
def callout(text):
    t = doc.add_table(rows=1, cols=1); t.style = "Table Grid"; cell = t.rows[0].cells[0]; shade(cell, "F3F6FA"); cell.text = ""
    r = cell.paragraphs[0].add_run(text); r.font.size = Pt(10.5)
    doc.add_paragraph().paragraph_format.space_after = Pt(2)

# ============================================================== capa
doc.add_heading("Turkesterona no rato e na próstata", 0)
P("O que a análise in silico mostra, e o que ela ainda não consegue dizer", italic=True, size=13, after=2)
P("Segundo artigo da Ana Clara · versão só com turkesterona, só em rato, com foco na próstata · 14 de dezembro de 2026", size=10, after=14)

# ============================================================== 1
H("1. Em poucas palavras")
P("Rodamos no computador tudo o que dava para saber sobre a turkesterona em rato: quais proteínas ela poderia tocar, como essas proteínas se conectam, se a molécula cabe no encaixe delas e se esse encaixe aguenta alguns bilionésimos de segundo de movimento. Sem dado de animal, é um mapa de hipóteses, não uma prova. O mapa diz cinco coisas:")
B([
 ("O receptor de androgênio (AR) aparece, mas sem força. ", f"É o 3º alvo previsto no rato, com probabilidade de {c(0.069,3)}. Vale olhar com calma: todas as probabilidades da turkesterona são baixas, a maior é {c(0.106,3)}."),
 ("No teste do encaixe, a turkesterona não entra no bolso do AR. ", "Nenhum dos modos testados ocupou o sítio onde a DHT se liga, enquanto a DHT e a testosterona entraram em todos. O resultado se repetiu com uma segunda função de pontuação."),
 ("Mas, na simulação com movimento, a turkesterona não foi expulsa. ", "Colocada à força no bolso, ficou ali pelos 5 ns simulados. Isso não confirma nem derruba a ideia de que ela não se liga ao AR: o teste de encaixe usa a proteína parada, e 5 ns é pouco."),
 ("O sinal mais estável é um tema, não uma proteína. ", "Os receptores nucleares de esteroides (AR, progesterona, glicocorticoide e mineralocorticoide) lideram o enriquecimento de vias em qualquer corte da lista. É a conclusão em que mais confiamos."),
 ("Fora do AR, o candidato mais interessante é a HSD11B1, uma enzima de glicocorticoides. ", f"A turkesterona cabe nela (−{c(10.05)} kcal/mol, contra −{c(11.27)} do ligante natural), mas o programa de previsão não a aponta no rato. Só uma linha de evidência."),
])

# ============================================================== 2
H("2. O que mudou em relação à versão anterior")
P("Esta versão tira a 20-hidroxiecdisona e tira o humano. Nada foi inventado para compensar, e isso tem um custo que preferimos deixar claro:")
B([
 "Sem o humano, a hipótese do receptor de estrogênio β (ERβ) perde o apoio que tinha: ESR1 e ESR2 estavam entre os 10 primeiros alvos humanos, mas nenhum dos dois aparece nas previsões do rato.",
 "A HSD11B1 também só era prevista no humano. No rato, a evidência dela vem apenas do encaixe.",
 "A comparação entre humano e rato saiu. No lugar, entrou uma pergunta que só depende do rato: o resultado muda se a gente olhar os 10, 25 ou 50 primeiros alvos? (Resposta na Figura 3.)",
 "O encaixe (docking) continua usando algumas estruturas de proteínas humanas ou de camundongo, porque para a maioria desses alvos não existe estrutura de rato com um ligante no sítio. Marcamos nas figuras com R (rato), M (camundongo) e H (ortólogo humano) e calculamos quanto do bolso é idêntico ao do rato.",
 "A simulação de movimento ficou só com o AR de rato; a do ERβ (estrutura humana) saiu do relatório.",
])

# ============================================================== 3
H("3. Como fizemos, sem jargão")
table(["Etapa", "O que é, em uma frase", "Para que serve aqui"], [
 ["Previsão de alvos (SwissTargetPrediction)", "Compara a molécula com ligantes conhecidos e lista as proteínas mais prováveis.", "Gera a lista de candidatos no rato."],
 ["Rede e vias (STRING e Reactome)", "Mostra quais candidatos trabalham juntos e em que processos biológicos eles se concentram.", "Diz se a lista aponta para um tema ou é só ruído."],
 ["Associação com a próstata (Open Targets)", "Pontua o quanto cada gene já foi ligado a hiperplasia prostática e a câncer de próstata.", "Destaca o que importa para a próstata."],
 ["Redocking", "Devolve ao receptor o ligante que veio na estrutura cristalográfica e vê se o programa o coloca no lugar certo.", "Prova que o método de encaixe funciona antes de usá-lo."],
 ["Docking", "Testa se a turkesterona cabe no bolso e com que pontuação.", "Separa o que cabe do que não cabe."],
 ["Dinâmica molecular", "Deixa proteína, ligante e água se mexerem no computador.", "Vê se o encaixe se mantém quando nada está parado."],
], widths=[4.3, 7.0, 5.1])
P("A turkesterona foi comparada sempre com moléculas que sabemos que se ligam: a DHT e a testosterona (referências do AR) e o ligante que veio em cada estrutura cristalográfica. Sem esse ponto de comparação, um número de docking não quer dizer nada.")

# ============================================================== 4
H("4. O que encontramos")
H("4.1 A molécula", 2)
P("A turkesterona é grande e cheia de hidroxilas, o que explica boa parte do perfil previsto pelo ADMETlab:")
table(["Propriedade", "Valor", "Como ler"], [
 ["Massa / TPSA", f"496,3 g/mol / {c(158.68)} Å²", "TPSA acima de ~140 costuma atrapalhar a passagem por membranas"],
 ["logP / QED", f"{c(0.884,3)} / {c(0.295,3)}", "Muito polar; pouco parecida com um fármaco típico"],
 ["Absorção oral", "Caco-2 −4,782; substrato de P-gp", "Alta probabilidade de biodisponibilidade abaixo de 50%"],
 ["Nefrotoxicidade / genotoxicidade / carcinogenicidade", f"{c(adm['Drug-induced Nephrotoxicity'],3)} / {c(adm['Genotoxicity'],3)} / {c(adm['Carcinogenicity'],3)}", "Probabilidades altas do modelo, não medidas; merecem atenção"],
 ["NR-AR / NR-ER", "negativo / positivo (++)", "O modelo não prevê ação no AR, mas prevê no receptor de estrogênio"],
], widths=[5.0, 5.2, 6.2])
P("São probabilidades de um modelo de aprendizado de máquina. O ADMETlab não diz nada sobre quanto da molécula chegaria à próstata.", italic=True, size=10)

H("4.2 Quais proteínas a turkesterona poderia tocar no rato", 2)
P("A lista de 25 alvos é dominada por proteínas de probabilidade baixa: só quatro passam de 0,04 (Slc6a4, Nr4a2, Ar e Cyp51a1). O Ar é o único dos quatro com ligação forte à próstata no Open Targets (0,84 para câncer de próstata e 0,32 para hiperplasia benigna). Os outros receptores de esteroides que estão na lista (Pgr, Nr3c1, Nr3c2) vêm logo atrás, e o Nr3c1 e o Pgr também têm associação relevante com câncer de próstata (0,41 e 0,34).")
figure("Fig1_alvos_rede_rato.png", "Figura 1. (A) Os 25 alvos previstos para a turkesterona no rato, com a associação de cada um com hiperplasia prostática (BPH) e câncer de próstata (PCa). (B) Rede STRING dos 25 alvos. (C) Vias do Reactome enriquecidas, uma por grupo.")
P("Na rede, o AR, o Pgr, o Nr3c1 e o Nr3c2 aparecem ligados entre si, e o Reactome confirma o tema: a via de transcrição por receptores nucleares é a mais enriquecida, com 5 dos nossos genes (Ar, Nr3c1, Nr3c2, Nr4a2 e Pgr) e FDR de 2 × 10⁻⁵. As outras três (receptores de prostanoides, biossíntese de colesterol e tráfego de receptores AMPA) são menores e menos convincentes.")
figure("Fig2_top10_e_associacao_prostata.png", "Figura 2. (A) Os dez alvos de maior probabilidade. (B) Probabilidade da previsão contra a associação do gene com câncer de próstata: o Ar é o único que está alto nos dois eixos.", 15.5)
P("Um cuidado com a sensibilidade: a conclusão mudaria se tivéssemos olhado mais ou menos alvos? Não. Com os 10, os 25 ou os 50 primeiros, a via de receptores nucleares continua sendo a mais forte (Figura 3A). Já os genes do eixo androgênico se distribuem pelo ranking: Ar (3º), Pgr (8º), Nr3c2 (9º), Nr3c1 (10º), Shbg (14º), Cyp19a1 (23º) e Cyp17a1 (33º). Hsd11b1, Srd5a2, Esr1 e Esr2 não aparecem entre os alvos previstos (Figura 3B).")
figure("Fig3_sensibilidade_corte_e_eixo_androgenico.png", "Figura 3. (A) Enriquecimento da via de receptores nucleares com os 10, 25 e 50 primeiros alvos. (B) Posição dos genes do eixo androgênico na lista de previsões do rato.", 15.5)

H("4.3 A turkesterona cabe nos bolsos?", 2)
P("Antes de qualquer comparação, conferimos se o método funciona: em 11 das 13 estruturas o programa devolveu o ligante cristalográfico à pose certa (erro máximo de 2 Å; no AR, entre 0,29 e 0,38 Å). As duas exceções são as duas estruturas do PPARγ, que serviriam de controle negativo e por isso não valem como controle. O Nr3c2 passou por um cálculo alternativo, explicado nos limites.")
rows = []
spec = {"Ar": "R", "Ar-2QPY": "M", "Hsd11b1": "M", "Nr3c1": "M"}
nome = {"Ar": "AR (1I37)", "Ar-2QPY": "AR (2QPY)", "Esr1": "ERα", "Esr2": "ERβ", "Nr3c1": "GR (glicocorticoide)", "Nr3c2": "MR (mineralocorticoide)", "Pgr": "PR (progesterona)", "Hsd11b1": "HSD11B1", "Cyp17a1": "CYP17A1", "Cyp19a1": "CYP19A1 (aromatase)", "Shbg": "SHBG"}
for g in ["Ar", "Ar-2QPY", "Esr1", "Esr2", "Nr3c1", "Nr3c2", "Pgr", "Hsd11b1", "Cyp17a1", "Cyp19a1", "Shbg"]:
    r = res.loc[g]; sp = spec.get(g, "H")
    tur = "–" if pd.isna(r.TUR_best_in_site) else f"−{c(abs(r.TUR_best_in_site))}"
    rows.append([nome[g], sp, f"{c(r.TUR_pct_modes_in_site,0)}%", tur, f"{c(r.DHT_pct_modes_in_site,0)}%", f"−{c(abs(r.ref_best))}"])
table(["Receptor / enzima", "Estr.", "Turkesterona: modos no sítio", "Turkesterona: melhor escore", "DHT: modos no sítio", "Ligante natural: escore"], rows, widths=[4.4, 1.2, 3.1, 3.0, 2.4, 2.9], font=9)
P("Estr. = espécie da estrutura (R rato, M camundongo, H ortólogo humano). Escores em kcal/mol; mais negativo = melhor; – = nenhum modo ocupou o sítio. Diferenças menores que 2 a 3 kcal/mol não devem ser interpretadas, e escores só se comparam dentro do mesmo receptor.", italic=True, size=9.5)
P("A leitura é simples. Nos receptores de esteroides, a turkesterona não entrou em nenhum modo, e a DHT e a testosterona entraram em quase todos; ou seja, o método sabe reconhecer um esteroide pequeno e liso, e a turkesterona, com sua cadeia lateral cheia de oxigênio, não cabe no bolso fechado do AR. Nas enzimas, o quadro é outro: na HSD11B1 ela entrou em 86% dos modos, com 7 contatos em comum com o ligante natural; na CYP17A1, em 37%; e na SHBG, em 83%, mas 3,8 kcal/mol pior que a DHT. Na CYP19A1 o único modo que ocupa o sítio tem escore de −0,75 kcal/mol, que não é ligação. Com a função Vinardo, o AR e o ERβ continuaram sem nenhum modo; já a HSD11B1 caiu para 31%, a CYP17A1 para 10% e a SHBG para 38%, o que mostra que essas poses são menos firmes.")
figure("Fig4_redocking_docking.png", "Figura 4. (A) Redocking do ligante cristalográfico. (B) Checagem com a função Vinardo. (C) Melhor escore do Vina no sítio ortostérico. (D) Percentual de modos dentro do sítio.", 15.8)
figure("Fig6_poses_docking_rato.png", "Figura 6. Melhor pose da turkesterona (laranja) contra o ligante cristalográfico (cinza). No AR nenhum modo ocupa o sítio, então a figura mostra o melhor modo em qualquer lugar da caixa; na HSD11B1 a turkesterona ocupa o sítio do corticosterona.", 15.2)

H("4.4 O encaixe se sustenta com tudo se mexendo?", 2)
P("Simulamos o AR de rato com a DHT (controle, duas repetições de 10 ns) e com a turkesterona colocada à força no bolso, alinhando seu núcleo esteroide à DHT (uma repetição de 5 ns). Os números:")
mm = md.set_index(["sistema", "replica"])
table(["Sistema", "RMSD médio do ligante", "Maior deslocamento", "Contatos com a proteína"], [
 ["AR + DHT, repetição 1", f"{c(mm.loc[('AR_DHT','rep1'),'rmsd_lig_mean'])} Å", f"{c(mm.loc[('AR_DHT','rep1'),'disp_max'])} Å", f"{c(mm.loc[('AR_DHT','rep1'),'contacts_mean'],0)}"],
 ["AR + DHT, repetição 2", f"{c(mm.loc[('AR_DHT','rep2'),'rmsd_lig_mean'])} Å", f"{c(mm.loc[('AR_DHT','rep2'),'disp_max'])} Å", f"{c(mm.loc[('AR_DHT','rep2'),'contacts_mean'],0)}"],
 ["AR + turkesterona (forçada)", f"{c(mm.loc[('AR_TUR_forcada','rep1'),'rmsd_lig_mean'])} Å", f"{c(mm.loc[('AR_TUR_forcada','rep1'),'disp_max'])} Å", f"{c(mm.loc[('AR_TUR_forcada','rep1'),'contacts_mean'],0)}"],
], widths=[5.8, 3.8, 3.4, 3.4])
P("A DHT fica no lugar, e com as duas ligações de hidrogênio esperadas (Asn705 em 88 a 90% do tempo e Thr877 em 85 a 89%). A turkesterona também fica: mantém a ligação com a Asn705 (97%) e ganha contatos extras, mas perde a Thr877. Os dois ficaram abaixo dos critérios de estabilidade que tínhamos fixado (RMSD ≤ 2,5 Å e deslocamento ≤ 5 Å).")
callout("Como interpretar sem exagerar: o fato de a turkesterona ter ficado não prova que ela se liga ao AR. Ela começou numa pose construída por alinhamento, o tempo foi curto (5 ns), foi uma única repetição, e a energia de ligação estimada (−59 contra −48 da DHT) sai maior só porque a molécula é maior, então ela não serve para comparar. O que a simulação mostra é que o bolso acomoda a molécula quando ela já está lá. A pergunta que sobra é se ela chegaria ali e se ficaria por 100 ns.")
figure("Fig5_dinamica_molecular_AR_rato.png", "Figura 5. Estabilidade do ligante nas simulações do AR de rato: RMSD do ligante, deslocamento do seu centro de massa e RMSD do esqueleto da proteína.", 15.8)

# ============================================================== 5
H("5. As hipóteses, uma a uma")
P("As hipóteses foram escritas antes do docking e da simulação, a partir da literatura. A avaliação abaixo usa só os dados do rato; a hipótese original que comparava humano e rato foi substituída pela da sensibilidade ao corte.")
table(["", "Hipótese", "O que encontramos", "Nota"], [
 ["H1", "A turkesterona não ocupa o bolso do AR.", "Docking: 0% dos modos no AR de rato e de camundongo, repetido com Vinardo. Previsão: o Ar é o 3º alvo, mas com probabilidade baixa. Simulação forçada: pose estável em 5 ns.", "Parcial. O encaixe apoia; a simulação curta não confirma."],
 ["H2", "Efeito indireto via enzimas de esteroides.", "HSD11B1: cabe (86%), mas não é prevista no rato. CYP17A1: previsão em 33º, encaixe em 37% (10% no Vinardo). CYP19A1: previsão em 23º, escore sem sentido (−0,75). Sem simulação.", "Parcial, fraca. Só a HSD11B1 tem encaixe bom."],
 ["H3", "O ERβ é um alvo.", "Esr1 e Esr2 não aparecem entre as previsões do rato; o Reactome do rato não traz grupo estrogênico; nenhum modo no sítio.", "Sem evidência no rato."],
 ["H4", "A SHBG é um alvo plausível.", "Previsão em 14º (probabilidade 0,0025, muito baixa); encaixe em 83% dos modos, mas 3,8 kcal/mol pior que a DHT e 38% no Vinardo. Sítio 84% idêntico ao de rato.", "Parcial. No rato adulto a proteína equivalente é a ABP, e não há SHBG no sangue."],
 ["H5", "O sinal de receptores nucleares não depende do corte Top K.", "A via de receptores nucleares é a mais enriquecida com 10, 25 e 50 alvos (FDR 3,6 × 10⁻⁸, 2,0 × 10⁻⁵ e 2,5 × 10⁻⁶).", "Apoiada."],
], widths=[1.1, 3.6, 8.1, 3.7], font=9)

# ============================================================== 6
H("6. O que limita este trabalho")
B([
 ("Sem dado de animal. ", "Nada aqui diz que a turkesterona faz algo na próstata do rato. É um mapa para escolher o que testar."),
 ("As probabilidades são baixas. ", "O máximo da lista é 0,106; um alvo previsto com 0,069 não é uma descoberta."),
 ("O docking usa a proteína parada. ", "Isso pode explicar por que a turkesterona 'não entra' no bolso do AR e depois 'fica' na simulação."),
 ("Várias estruturas são de outra espécie. ", "O bolso é idêntico ao do rato no AR, no GR, no MR, no PR, no ER e na CYP19A1; na HSD11B1 é 76,5% igual (4 trocas), na CYP17A1 80% e na SHBG 84%."),
 ("A simulação é curta. ", "5 a 10 ns, uma ou duas repetições. Não mede afinidade e não prova estabilidade de longo prazo."),
 ("O controle negativo falhou. ", "As duas estruturas do PPARγ não passaram no redocking, então não há prova de que o método recusa o que não deve se ligar. Também não fizemos o teste com moléculas 'isca' (enriquecimento)."),
 ("Um redocking foi validado por outro cálculo. ", "No Nr3c2 o programa de comparação falhou por um detalhe de ligações do ligante cristalográfico; o erro foi recalculado pareando átomos por elemento (0,36 a 0,42 Å)."),
 ("Tudo isso é sobre uma molécula só. ", "Retirar a 20-hidroxiecdisona simplificou o texto, mas também tirou o contraste com uma molécula parecida."),
])

# ============================================================== 7
H("7. O que falta para fortalecer")
B([
 "Simulações longas: 3 repetições de 100 ns para o AR com DHT e com turkesterona, partindo também de uma pose que o docking encontre sozinho.",
 "HSD11B1 e CYP17A1 em simulação (exige parâmetros para o cofator NADPH e para o heme).",
 "Um controle negativo que passe no redocking e o teste de enriquecimento.",
 "Se houver dados da Ana: ensaio de ligação ao AR e atividade da HSD11B1 na próstata de rato, que são as duas perguntas que este mapa deixa em aberto.",
])

# ============================================================== 8
H("8. Palavras que aparecem")
table(["Termo", "O que quer dizer"], [
 ["Docking / modo", "Encaixe de uma molécula num bolso. Cada tentativa gera 'modos', ou posições possíveis."],
 ["Sítio ortostérico", "O bolso onde o ligante natural se liga."],
 ["Redocking", "Teste de validação: devolver o ligante original da estrutura e ver se o programa o recoloca no lugar certo."],
 ["RMSD", "Distância média, em Å, entre duas posições da mesma molécula. Perto de 0 = no mesmo lugar."],
 ["Escore do Vina (kcal/mol)", "Pontuação do encaixe; mais negativa é melhor. Não é afinidade medida e erra 2 a 3 kcal/mol."],
 ["FDR", "Probabilidade ajustada de um enriquecimento ter surgido por acaso (quanto menor, melhor)."],
 ["Open Targets (BPH / PCa)", "Pontuação de 0 a 1 do quanto o gene já foi ligado a hiperplasia prostática benigna ou a câncer de próstata."],
], widths=[4.3, 12.1])

H("9. Onde está cada coisa")
B([
 "Figuras (PNG, PDF e TIFF a 600 dpi) e legendas em inglês: Entrega_turquesterona_rato_prostata/Figuras e Legendas_figuras.md.",
 "Scripts que geram as figuras e este relatório: codigo/figuras_rato.",
 "Dados de entrada: pastas 01_ADMET, 02_STP, 03_Rede_Reactome, 04_Docking, 05_Dinamica_molecular e 08_Material_suplementar. Elas ainda contêm as linhas da 20-hidroxiecdisona e do humano, que este relatório e as figuras não usam.",
 "O registro original das hipóteses (06_Hipoteses_e_integracao) foi mantido como foi escrito, com as duas moléculas.",
])
out = os.path.join(ENT, "RELATORIO_turkesterona_rato_prostata.docx"); doc.save(out); print("salvo", out)
