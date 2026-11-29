# One-Click PDF Compilation Guide (Overleaf / arXiv / Local TeX)

All three manuscripts (`PaperA_CausalSet_CQ_Gravity.tex`, `PaperB_OpenBubble_DarkEnergy.tex`, and `PaperC_3p1D_Spectral_Unification.tex`) use standard TeX Live packages (`amsmath`, `amssymb`, `amsthm`, `mathtools`, `graphicx`, `booktabs`, `array`, `geometry`, `hyperref`, `cite`, `xcolor`) and include `\graphicspath{{./}{../}{../figures/}}`.

## Option 1: Compile in Overleaf (30 seconds, zero setup)

Upload `ContinuousOntology_v2.0_Zenodo.zip` into a new Overleaf project (or a flat bundle of the `.tex` files, `references.bib` and the figures each manuscript cites), then:

- Select `PaperA_CausalSet_CQ_Gravity.tex` → **Recompile** → download `PaperA.pdf`.
- Select `PaperB_OpenBubble_DarkEnergy.tex` → **Recompile** → download `PaperB.pdf`.
- Select `PaperC_3p1D_Spectral_Unification.tex` → **Recompile** → download `PaperC.pdf`.

## Option 2: arXiv submission (`gr-qc`, `astro-ph.CO`, `hep-ph`)

Upload the corresponding flat bundle. The figures each manuscript actually includes are listed by
`grep -o 'includegraphics{[^}]*}' papers/Paper*.tex`.

## Option 3: Local TeX Live / MiKTeX

```bash
cd papers
pdflatex PaperA_CausalSet_CQ_Gravity.tex
bibtex PaperA_CausalSet_CQ_Gravity
pdflatex PaperA_CausalSet_CQ_Gravity.tex
pdflatex PaperA_CausalSet_CQ_Gravity.tex
```

(Repeat identically for Paper B and Paper C.)
