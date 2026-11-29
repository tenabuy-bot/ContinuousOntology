# Continuous Ontology Causal-Growth Framework (v1.8)
### Complete Trilogy Manuscripts, Reproducible Numerical & Monte Carlo Verification (23/23), Inflationary CQ B-Modes, Full 2-Loop Pati-Salam Thresholds, Non-Local Johnston Full-Spectrum CAMB & Lean 4 Formalization

**Author:** Wei Xiong (熊巍)  
**Version:** `v1.8.0` (2026-11-29)  
**License:** Code & Lean 4 proofs under MIT License; manuscripts, figures & documentation under CC-BY-4.0.

---

## Overview

Complete, self-contained, bit-reproducible archive of the Continuous Ontology Causal-Growth Framework (v1.8), strictly (3+1)-dimensional, with zero extra spatial dimensions, zero supersymmetry and no hidden parameter smuggling.

### What's New in `v1.8.0`

- **P6 — inflationary classical-quantum B-modes and the three-branch verdict.** `p6_inflation_cq_bmode_audit.py` evolves 4,000 stochastic-differential-equation trajectories of the endogenous CQ decoherence kernel through inflation, separates the tensor spectrum into the three admissible branches, and locks the fourth verdict on the primordial B-mode amplitude against the current and next-generation CMB bounds.
- **P7 — full 2-loop CCvS Pati-Salam thresholds and the neutron–antineutron laboratory.** `p7_patisalam_2loop_nnbar_audit.py` runs the complete 2-loop Chamseddine–Connes–van Suijlekom Pati–Salam threshold matching (zero SUSY), converts it into the DUNE/ESS neutron–antineutron oscillation reach and the K_L → μe branching-ratio bound, and reports the surviving window.
- **P8 — non-local Johnston (NL-1/NL-3) injected into CAMB 2.0.5 full spectra.** `p8_nonlocal_johnston_camb_fullspec_audit.py` promotes the forward-only Johnston retarded propagator from the background fit to the full CAMB 2.0.5 Boltzmann arena, with both full covariance supernova samples, and reports the joint verdict against LCDM and the local dark-energy alternatives.

---

## Core Archive Contents

1. **Three decoupled, journal-ready LaTeX manuscripts** (`papers/`): Paper A (*gr-qc*), Paper B (*astro-ph.CO*) and Paper C (*hep-ph/hep-th*), plus `references.bib` and an Overleaf/arXiv compile guide.
2. **22 independent Python numerical verification & Monte Carlo scripts** (`scripts/`) plus the master harness `run_all_v1_checks.py`, generating **21 publication-grade verdict figures** (`figures/`; the trilogy figures are English-only `DejaVu Sans` artwork).
3. **Zero-dependency, zero-`sorry`, zero-custom-axiom Lean 4.36.0 formalization library** (`lean4_formal/`): 8 modules, **122 theorems**, 28 definitions, **0 `sorry`**, **0 custom axioms**, with 22 `#print axioms` kernel audits and the constructive non-vacuousness models (`finChainGrow`, `ExactRat`). `lake build` completes 18/18 jobs.
4. **Master Chinese Technical Archive** (`docs/`): the complete specification with strict three-cabinet segregation (proved assets / 3.5 remaining honest open problems / 28 sealed dead ends).

---

## One-Click Full Reproduction (23/23 Checks)

### 1. Python environment
```bash
pip install -r requirements.txt
```

### 2. Run all 22 numerical scripts + the Lean 4 verification
```bash
cd scripts
python run_all_v1_checks.py
```
*(Generates all 21 verdict figures and builds the Lean library; the archived results are in `VERIFICATION_REPORT.txt`.)*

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
│   └── 连续本体因果生长框架_零水分纲领_v1.8.md
├── scripts/
│   ├── run_all_v1_checks.py
│   ├── (22 independent numerical & Monte Carlo verification scripts)
│   └── data/ (official public Planck/PR4/Pantheon+/DES-Dovekie data + DATA_SOURCES.md)
├── figures/
│   └── (*.png — 21 verified publication-grade figures)
└── lean4_formal/
    ├── lean-toolchain
    ├── lakefile.toml
    ├── ContinuousOntology.lean
    └── ContinuousOntology/*.lean (7 proof & model modules, 0 sorry)
```

---

## Scientific Integrity & Honest Open Boundaries

Cabinet 2 of the specification lists what is still open, quoted here rather than hidden:

1. the last pure-mathematics bit of the N_g = 3 versus 4 selection (non-associative exceptional Jordan algebra h_3(O) and its bridge to a chiral three-generation causal-set action);
2. the deep strong-field boundary: the N → ∞ thermodynamic limit of the full 4D non-linear Benincasa–Dowker path integral, and the horizon-interior master equation;
3. the computational boundary: multi-vertex non-perturbative 256^N dynamical lattice Monte Carlo for the Z_16 symmetry-protected mass generation;
4. the engineering interface: Linux `cobaya + Plik/HiLLiPoP` foreground marginalisation and the K_1(kτ) / Boltzmann continuous-analysis proofs in Mathlib's ℝ.

Kernel-checked Lean theorems establish the stated mathematical propositions; they do not by themselves certify that those propositions are the correct description of nature.
