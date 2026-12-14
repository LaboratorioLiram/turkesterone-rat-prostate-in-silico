# -*- coding: utf-8 -*-
"""Teste de robustez: o enriquecimento do Reactome (Top 25, rato) se mantem sem o AR e sem os outros receptores de esteroides?"""
import os
HERE = os.path.dirname(os.path.abspath(__file__))
import os, sys, time
import pandas as pd, requests
sys.stdout.reconfigure(encoding="utf-8")
BASE = os.environ.get("PROJECT_ROOT", os.getcwd()); TAB = os.path.join(BASE, "Reactome_turkesterona_prostata", "Tabelas")
stp = pd.read_csv(os.path.join(BASE, "02_STP", "STP_TUR_Rattus_norvegicus.tsv"), sep="\t", dtype={"uniprot": str}).sort_values("rank").head(25)
CASES = [("Todos os 25 alvos", []), ("Sem o Ar", ["Ar"]), ("Sem Ar e Pgr", ["Ar", "Pgr"]), ("Sem Ar, Pgr, Nr3c1 e Nr3c2", ["Ar", "Pgr", "Nr3c1", "Nr3c2"]), ("Sem os 4 e sem Nr4a2", ["Ar", "Pgr", "Nr3c1", "Nr3c2", "Nr4a2"])]
rows = []
for lab, rm in CASES:
    d = stp[~stp.gene.isin(rm)]; ids = [u for x in d.uniprot for u in x.split("&")]
    for i in range(4):
        r = requests.post("https://reactome.org/AnalysisService/identifiers/?interactors=false&includeDisease=false&pageSize=1000&page=1&sortBy=ENTITIES_PVALUE&order=ASC&resource=TOTAL", data="\n".join(ids), headers={"Content-Type": "text/plain"}, timeout=240)
        if r.status_code == 200 and r.text.strip(): break
        time.sleep(2)
    p = [x for x in r.json()["pathways"] if x["species"]["name"] == "Rattus norvegicus"]
    nr = [x for x in p if x["name"] == "Nuclear Receptor transcription pathway"]
    sig = [x for x in p if x["entities"]["fdr"] <= 0.05]
    best = min(p, key=lambda x: x["entities"]["fdr"])
    rows.append(dict(cenario=lab, alvos=len(d), NR_encontrados=nr[0]["entities"]["found"] if nr else 0, NR_fdr=nr[0]["entities"]["fdr"] if nr else float("nan"),
                     vias_significativas=len(sig), melhor_via=best["name"], melhor_fdr=best["entities"]["fdr"]))
    print(rows[-1], flush=True); time.sleep(0.5)
pd.DataFrame(rows).to_csv(os.path.join(TAB, "robustez_sem_receptores.csv"), index=False, encoding="utf-8-sig")
