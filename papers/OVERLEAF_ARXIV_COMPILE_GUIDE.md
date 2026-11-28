# One-Click PDF Compilation Guide (Overleaf / arXiv / Local TeX)

All three manuscripts (`PaperA_CausalSet_CQ_Gravity.tex`, `PaperB_OpenBubble_DarkEnergy.tex`, and `PaperC_3p1D_Spectral_Unification.tex`) use standard TeX Live packages (`amsmath`, `amssymb`, `amsthm`, `mathtools`, `graphicx`, `booktabs`, `array`, `geometry`, `hyperref`, `cite`, `xcolor`) and include `\graphicspath{{./}{../}{../figures/}}`.

## Option 1: Compile in Overleaf (30 seconds, Zero Setup)
Upload any standalone flat bundle (`PaperA_arXiv_Overleaf_Bundle.zip`, `PaperB_arXiv_Overleaf_Bundle.zip`, or `PaperC_arXiv_Overleaf_Bundle.zip`), or upload `ContinuousOntology_v1.6_Zenodo.zip` into a new Overleaf project:
- Select `PaperA_CausalSet_CQ_Gravity.tex` → click **Recompile** → download `PaperA.pdf`.
- Select `PaperB_OpenBubble_DarkEnergy.tex` → click **Recompile** → download `PaperB.pdf`.
- Select `PaperC_3p1D_Spectral_Unification.tex` → click **Recompile** → download `PaperC.pdf`.

## Option 2: arXiv Submission (`gr-qc`, `astro-ph.CO`, `hep-ph`)
Upload the corresponding flat bundle directly to arXiv:
- **Paper A (`gr-qc`, v1.6)**: `PaperA_CausalSet_CQ_Gravity.tex`, `references.bib`, `p1_bd_operator_verdict.png`, `p2_cq_jump_verdict.png`, `p2_cabinet2_rsg_eta_verdict.png`.
- **Paper B (`astro-ph.CO`, v1.6)**: `PaperB_OpenBubble_DarkEnergy.tex`, `references.bib`, `p3_full_cmb_sn_verdict.png`, `p4_dark_energy_verdict.png`, `p4_cabinet2_micro_verdict.png`, `p4_cabinet2_trace_action_verdict.png`.
- **Paper C (`hep-ph` / `hep-th`, v1.6)**: `PaperC_3p1D_Spectral_Unification.tex`, `references.bib`, `p5_sm_gauge_chiral_verdict.png`, `p5_cabinet2_sigma_verdict.png`.

## Option 3: Local TeX Live / MiKTeX
```bash
cd papers
pdflatex PaperA_CausalSet_CQ_Gravity.tex
bibtex PaperA_CausalSet_CQ_Gravity
pdflatex PaperA_CausalSet_CQ_Gravity.tex
pdflatex PaperA_CausalSet_CQ_Gravity.tex
```
(Repeat identically for Paper B and Paper C.)
