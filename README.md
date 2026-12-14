# Turkesterone in rat: in silico analysis with focus on the prostate

In silico analysis of turkesterone (rat only): SwissTargetPrediction targets, STRING network, Reactome pathway enrichment, docking with redocking validation (AutoDock Vina, Vinardo check) and pilot molecular dynamics of the rat androgen receptor (OpenMM).

- `deliverable/figure and tables.docx`: 8 figures and 8 tables with titles and legends.
- `deliverable/Relatório.docx`: full report (Portuguese).
- `deliverable/Figuras/`: figures as 600 dpi TIFF.
- `deliverable/Tabelas Reactome/`: Reactome results (25 and 50 targets), pathway panel, gene x pathway matrix, prostate-association enrichment, receptor-removal test.
- `analysis_scripts/`: scripts that generate the figures, tables and report. They expect the project folder layout of the analysis (input folders `01_ADMET`, `02_STP`, `03_Rede_Reactome`, `04_Docking`, `05_Dinamica_molecular`, `08_Material_suplementar`, plus `codigo/` for the docking and MD protocols). Set the environment variable `PROJECT_ROOT` to that folder (default: current directory). Python 3.12 with pandas, SciPy, matplotlib, python-docx, RDKit and MDAnalysis. The raw docking and MD trajectories are not included.

## Limitations
Prediction probabilities are low (maximum 0.106); the prostate link comes from Open Targets (human data matched by gene symbol), with no prostate expression or tissue exposure data; molecular dynamics are short (5-10 ns, 1-2 replicates) and the PPARG negative control failed redocking. This is a hypothesis map, not evidence of an effect in the animal.
