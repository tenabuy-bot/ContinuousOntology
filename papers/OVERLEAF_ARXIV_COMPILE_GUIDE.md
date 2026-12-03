# One-Click PDF Compilation Guide (Overleaf / arXiv / Local TeX)

All three manuscripts (`PaperA_CausalSet_CQ_Gravity.tex`, `PaperB_OpenBubble_DarkEnergy.tex`,
`PaperC_3p1D_Spectral_Unification.tex`) use standard TeX Live packages (`amsmath`, `amssymb`, `amsthm`,
`mathtools`, `graphicx`, `booktabs`, `array`, `geometry`, `hyperref`, `cite`, `xcolor`) and set
`\graphicspath` to the `figures/` directory.

## Option 1: Overleaf

Upload `ContinuousOntology_v3.1_Zenodo.zip` into a new Overleaf project, select the manuscript and recompile.

## Option 2: arXiv

Upload a flat bundle containing the `.tex` file, `references.bib`, and every figure that the manuscript
includes (`grep -o "includegraphics{[^}]*}"` lists them).

## Option 3: Local TeX Live / MiKTeX

```bash
cd papers
pdflatex PaperA_CausalSet_CQ_Gravity.tex
bibtex PaperA_CausalSet_CQ_Gravity
pdflatex PaperA_CausalSet_CQ_Gravity.tex
pdflatex PaperA_CausalSet_CQ_Gravity.tex
```

(Repeat for Paper B and Paper C.)
