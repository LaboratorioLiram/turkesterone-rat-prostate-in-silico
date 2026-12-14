# -*- coding: utf-8 -*-
"""Sensibilidade do enriquecimento (Reactome) ao corte Top K, so turkesterona em rato."""
import os
HERE = os.path.dirname(os.path.abspath(__file__))
import os, sys, importlib.util
import pandas as pd
BASE = os.environ.get("PROJECT_ROOT", os.getcwd())
spec = importlib.util.spec_from_file_location("rede", os.path.join(BASE, "codigo", "03_rede_reactome.py")); rede = importlib.util.module_from_spec(spec); spec.loader.exec_module(rede)
d = pd.read_csv(os.path.join(BASE, "02_STP", "STP_TUR_Rattus_norvegicus.tsv"), sep="\t", dtype={"uniprot": str}).sort_values("rank")
rows = []
for K in (10, 25, 50):
    top = d.head(K); ups = [u for x in top.uniprot for u in x.split("&")]
    path, nf, tok = rede.reactome(ups, "Rattus_norvegicus"); path = rede.cluster(path)
    nr = [p for p in path if "Nuclear Receptor transcription" in p["pathway"]]
    best = min(path, key=lambda p: p["fdr"]) if path else None
    rows.append(dict(K=K, n_genes=len(ups), n_pathways=len(path), n_clusters=len({p["cluster"] for p in path}),
                     NR_fdr=nr[0]["fdr"] if nr else float("nan"), NR_genes_found=nr[0]["found"] if nr else 0,
                     best_pathway=best["pathway"] if best else "", best_fdr=best["fdr"] if best else float("nan")))
    print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv(os.path.join(BASE, "03_Rede_Reactome", "sensibilidade_topK_rato_TUR.csv"), index=False)
