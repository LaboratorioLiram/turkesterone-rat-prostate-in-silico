# -*- coding: utf-8 -*-
"""Analise de Reactome da turkesterona (rato) com foco na prostata. Pasta propria; nao altera as figuras/tabelas ja entregues.
1) Reactome (Analysis Service, sem projecao para humano, sem interatores) para os Top 25 e Top 50 alvos previstos no rato;
2) TODAS as vias com algum acerto (nao so as significativas), com o genes encontrados e a categoria de topo da hierarquia;
3) painel de vias de androgenio/esteroides/AR; 4) associacao dos genes com prostata (Open Targets) e teste de enriquecimento."""
import os
HERE = os.path.dirname(os.path.abspath(__file__))
import os, re, json, time, sys
sys.stdout.reconfigure(encoding="utf-8")
import numpy as np, pandas as pd, requests
from scipy.stats import hypergeom, fisher_exact

BASE = os.environ.get("PROJECT_ROOT", os.getcwd())
OUT = os.path.join(BASE, "Reactome_turkesterona_prostata"); TAB = os.path.join(OUT, "Tabelas"); os.makedirs(TAB, exist_ok=True)
stp = pd.read_csv(os.path.join(BASE, "02_STP", "STP_TUR_Rattus_norvegicus.tsv"), sep="\t", dtype={"uniprot": str}).sort_values("rank").reset_index(drop=True)
ot = json.load(open(os.path.join(BASE, "08_Material_suplementar", "OpenTargets_prostate_scores.json")))
RAT = "Rattus norvegicus"
PANEL = [  # (nome exato ou inicio, rotulo curto)
    ("Nuclear Receptor transcription pathway", "Nuclear receptor transcription"),
    ("SUMOylation of intracellular receptors", "SUMOylation of intracellular receptors"),
    ("HSP90 chaperone cycle for steroid hormone receptors", "HSP90 cycle, steroid hormone receptors"),
    ("Activated PKN1 stimulates transcription of AR", "PKN1 → AR genes KLK2/KLK3 (PSA)"),
    ("Androgen biosynthesis", "Androgen biosynthesis"),
    ("Metabolism of steroid hormones", "Metabolism of steroid hormones"),
    ("Metabolism of steroids", "Metabolism of steroids"),
    ("Estrogen biosynthesis", "Estrogen biosynthesis"),
    ("Estrogen-dependent gene expression", "Estrogen-dependent gene expression"),
    ("Signaling by Nuclear Receptors", "Signaling by nuclear receptors"),
    ("Cholesterol biosynthesis", "Cholesterol biosynthesis"),
]

def genes_of(row):
    g = str(row.gene).split("+"); u = str(row.uniprot).split("&")
    return list(zip(u, g)) if len(u) == len(g) else [(x, str(row.gene)) for x in u]
u2g = {}
for r in stp.itertuples():
    for u, g in genes_of(r): u2g[u] = g

def pca(g): return float(ot["PCa"].get(g.upper(), 0.0))
def bph(g): return float(ot["BPH"].get(g.upper(), 0.0))

def getj(url, tries=5):
    for i in range(tries):
        try:
            r = requests.get(url, timeout=120)
            if r.status_code == 200 and r.text.strip(): return r.json()
        except Exception: pass
        time.sleep(1.5 * (i + 1))
    raise RuntimeError("falhou: " + url)

_anc = {}
def toplevel(st):
    if st not in _anc:
        try:
            a = getj(f"https://reactome.org/ContentService/data/event/{st}/ancestors")
            _anc[st] = a[0][-1]["displayName"] if a and a[0] else "(top level)"
        except Exception:
            _anc[st] = "?"
        time.sleep(0.1)
    return _anc[st]

def run(K):
    top = stp.head(K); ids = [u for x in top.uniprot for u in x.split("&")]
    r = requests.post("https://reactome.org/AnalysisService/identifiers/?interactors=false&includeDisease=false&pageSize=1000&page=1&sortBy=ENTITIES_PVALUE&order=ASC&resource=TOTAL",
                      data="\n".join(ids), headers={"Content-Type": "text/plain"}, timeout=240).json()
    tok = r["summary"]["token"]
    rows = []
    for p in r["pathways"]:
        if p["species"]["name"] != RAT: continue
        e = p["entities"]
        need = e["fdr"] <= 0.2 or any(p["name"].startswith(k) for k, _ in PANEL)
        found = []
        if need:
            f = getj(f"https://reactome.org/AnalysisService/token/{tok}/found/all/{p['stId']}?resource=TOTAL")
            found = sorted({u2g.get(x["id"], x["id"]) for x in f["entities"]}); time.sleep(0.12)
        rows.append(dict(K=K, stId=p["stId"], pathway=p["name"], found=e["found"], total=e["total"], ratio=e["ratio"], pvalue=e["pValue"], fdr=e["fdr"],
                         significant=e["fdr"] <= 0.05, genes_found=";".join(found),
                         top_level=toplevel(p["stId"]) if (e["fdr"] <= 0.2 or any(p["name"].startswith(k) for k, _ in PANEL)) else "",
                         prostate_max_PCa=max([pca(g) for g in found], default=np.nan) if found else np.nan,
                         prostate_max_BPH=max([bph(g) for g in found], default=np.nan) if found else np.nan))
    df = pd.DataFrame(rows)
    nnf = r.get("identifiersNotFound")
    print(f"Top {K}: {len(ids)} identificadores, {len(df)} vias de rato com algum acerto, {int(df.significant.sum())} significativas (FDR<=0,05); token {tok}", flush=True)
    return df, tok, nnf

res = {}; toks = {}
for K in (25, 50):
    df, tok, nnf = run(K); res[K] = df; toks[K] = tok
    df.to_csv(os.path.join(TAB, f"reactome_rato_TUR_Top{K}_todas_as_vias.csv"), index=False, encoding="utf-8-sig")
with open(os.path.join(TAB, "reactome_tokens.txt"), "w") as fh:
    for K, t in toks.items(): fh.write(f"Top {K}: https://reactome.org/PathwayBrowser/#/DTAB=AN&ANALYSIS={t}  (o link expira em alguns dias; as tabelas guardam o resultado)\n")

# painel de vias de androgenio / esteroides
pan = []
for key, lab in PANEL:
    row = {"via": lab}
    for K in (25, 50):
        d = res[K]; m = d[d.pathway.str.startswith(key)]
        if len(m):
            m = m.sort_values("fdr").iloc[0]
            row.update({f"found_{K}": int(m.found), f"total_{K}": int(m.total), f"fdr_{K}": m.fdr, f"genes_{K}": m.genes_found})
        else:
            row.update({f"found_{K}": 0, f"total_{K}": np.nan, f"fdr_{K}": np.nan, f"genes_{K}": ""})
    pan.append(row)
pan = pd.DataFrame(pan); pan.to_csv(os.path.join(TAB, "painel_vias_androgenio_prostata.csv"), index=False, encoding="utf-8-sig")
print(pan[["via", "found_25", "total_25", "fdr_25", "found_50", "total_50", "fdr_50"]].to_string(index=False))

# matriz gene x via (Top 25, vias significativas)
sig = res[25][res[25].significant].sort_values("fdr")
genes = sorted({g for s in sig.genes_found for g in s.split(";") if g}, key=lambda g: -pca(g))
mat = pd.DataFrame({p.pathway: [int(g in p.genes_found.split(";")) for g in genes] for p in sig.itertuples()}, index=genes)
mat.insert(0, "OT_PCa", [pca(g) for g in genes]); mat.insert(1, "OT_BPH", [bph(g) for g in genes])
mat.to_csv(os.path.join(TAB, "matriz_genes_x_vias_Top25.csv"), encoding="utf-8-sig")

# enriquecimento de genes associados a prostata entre os alvos previstos
def pcount(gs, f, th): return sum(1 for g in gs if f(g) >= th)
G25 = [g for r in stp.head(25).itertuples() for _, g in genes_of(r)]
Grest = [g for r in stp.iloc[25:60].itertuples() for _, g in genes_of(r)]
NBG = 20000
rows = []
for lab, f, th, key in (("câncer de próstata (OT ≥ 0,30)", pca, 0.30, "PCa"), ("hiperplasia prostática (OT ≥ 0,10)", bph, 0.10, "BPH")):
    kbg = sum(1 for v in ot[key].values() if v >= th); k = pcount(G25, f, th); n = len(G25)
    p_bg = hypergeom.sf(k - 1, NBG, kbg, n)
    kr = pcount(Grest, f, th); nr = len(Grest)
    odds, p_f = fisher_exact([[k, n - k], [kr, nr - kr]], alternative="greater")
    rows.append(dict(criterio=lab, n_top25=n, acertos_top25=k, fracao_top25=k / n, esperado_proteoma=n * kbg / NBG, fracao_proteoma=kbg / NBG, p_hipergeometrico_proteoma=p_bg,
                     n_posicoes_26_60=nr, acertos_26_60=kr, fracao_26_60=kr / nr, p_fisher_top25_vs_26_60=p_f,
                     genes_top25=";".join(g for g in G25 if f(g) >= th)))
enr = pd.DataFrame(rows); enr.to_csv(os.path.join(TAB, "enriquecimento_genes_prostata.csv"), index=False, encoding="utf-8-sig")
print(enr.drop(columns=["genes_top25"]).round(4).to_string(index=False)); print(enr[["criterio", "genes_top25"]].to_string(index=False))
