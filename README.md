# Continuous Ontology Causal-Growth Framework (v1.9)
### Complete Trilogy Manuscripts, Reproducible Numerical & Monte Carlo Verification (25/25), 4D Non-Abelian Overlap Instantons, Non-Perturbative Strong-Field CQ Black Holes & Lean 4 Formalization

**Author:** Wei Xiong (熊巍)  
**Version:** `v1.9.0` (2026-11-29)  
**License:** Code & Lean 4 proofs under MIT License; manuscripts, figures & documentation under CC-BY-4.0.

---

## Overview

Complete, self-contained, bit-reproducible archive of the Continuous Ontology Causal-Growth Framework (v1.9), strictly (3+1)-dimensional, with zero extra spatial dimensions, zero supersymmetry and no hidden parameter smuggling.

### What's New in `v1.9.0`

- **P9 — full 4D random Poisson Delaunay/Voronoi non-Abelian SU(2) BPST instantons.** `p9_4d_random_overlap_nonabelian_audit.py` builds the complete 4D random Poisson Delaunay/Voronoi complex, plants an SU(2) BPST instanton, and measures the exact chiral zero modes of the Neuberger overlap operator on the irregular complex, reporting the topological index and the chirality of the zero-mode sector.
- **P10 — non-perturbative Misner-Sharp regular black holes and CPTP CQ evaporation.** `p10_strongfield_bh_cq_evaporation_audit.py` solves the non-perturbative Misner-Sharp regular-black-hole geometry, extracts the primordial-black-hole Hawking-quiet ceiling, and integrates the completely-positive trace-preserving classical-quantum evaporation master equation, so the end-point of evaporation is decided rather than assumed.

---

## Core Archive Contents

1. **Three decoupled, journal-ready LaTeX manuscripts** (`papers/`): Paper A (*gr-qc*), Paper B (*astro-ph.CO*) and Paper C (*hep-ph/hep-th*), plus `references.bib` and an Overleaf/arXiv compile guide.
2. **24 independent Python numerical verification & Monte Carlo scripts** (`scripts/`) plus the master harness `run_all_v1_checks.py`, generating **23 publication-grade verdict figures** (`figures/`; the trilogy figures are English-only `DejaVu Sans` artwork).
3. **Zero-dependency, zero-`sorry`, zero-custom-axiom Lean 4.36.0 formalization library** (`lean4_formal/`): 8 modules, **122 theorems**, 28 definitions, **0 `sorry`**, **0 custom axioms**, with 22 `#print axioms` kernel audits and the constructive non-vacuousness models (`finChainGrow`, `ExactRat`). `lake build` completes 18/18 jobs.
4. **Master Chinese Technical Archive** (`docs/`): the complete specification with strict three-cabinet segregation (proved assets / 3 remaining honest open problems / 29 sealed dead ends).

---

## One-Click Full Reproduction (25/25 Checks)

### 1. Python environment
```bash
pip install -r requirements.txt
```

### 2. Run all 24 numerical scripts + the Lean 4 verification
```bash
cd scripts
python run_all_v1_checks.py
```
*(Generates all 23 verdict figures and builds the Lean library; the archived results are in `VERIFICATION_REPORT.txt`.)*

### 3. Build the Lean 4 proofs standalone (< 5 seconds)
```bash
cd lean4_formal
lake build
```
Requires Lean 4 `v4.36.0` (managed by `elan` via `lean-toolchain`). Zero external packages or Mathlib download required.

---

## Directory Structure

```text
.
├── README.md
├── CITATION.cff
├── LICENSE
├── requirements.txt
├── zenodo_metadata.json
├── VERIFICATION_REPORT.txt
├── SHA256SUMS.txt
├── papers/
│   ├── PaperA_CausalSet_CQ_Gravity.tex
│   ├── PaperB_OpenBubble_DarkEnergy.tex
│   ├── PaperC_3p1D_Spectral_Unification.tex
│   ├── references.bib
│   └── OVERLEAF_ARXIV_COMPILE_GUIDE.md
├── docs/
│   └── 连续本体因果生长框架_零水分纲领_v1.9.md
├── scripts/
│   ├── run_all_v1_checks.py
│   ├── (24 independent numerical & Monte Carlo verification scripts)
│   └── data/ (official public Planck/PR4/Pantheon+/DES-Dovekie data + DATA_SOURCES.md)
├── figures/
│   └── (*.png — 23 verified publication-grade figures)
└── lean4_formal/
    ├── lean-toolchain
    ├── lakefile.toml
    ├── ContinuousOntology.lean
    └── ContinuousOntology/*.lean (7 proof & model modules, 0 sorry)
```

---

## Scientific Integrity & Honest Open Boundaries

Cabinet 2 of the specification lists what is still open, quoted here rather than hidden:

1. the last pure-mathematics bit of the N_g = 3 versus 4 selection;
2. the exascale boundary: multi-vertex non-perturbative 256^N dynamical lattice Monte Carlo, and the N → ∞ thermodynamic limit of the full 4D non-linear BD path integral;
3. the engineering interface: Linux `cobaya + Plik/HiLLiPoP` foreground marginalisation and the K_1(kτ) / Boltzmann continuous-analysis proofs in Mathlib's ℝ.

Kernel-checked Lean theorems establish the stated mathematical propositions; they do not by themselves certify that those propositions are the correct description of nature.
