# Continuous Ontology Causal-Growth Framework (v1.6)
### Complete Trilogy Manuscripts, Reproducible Numerical & Monte Carlo Verification (16/16), Full-Boltzmann Cosmology, Horndeski KGB / Vainshtein Screening, 2-Loop Spectral RGE & Lean 4 Formalization

**Author:** Wei Xiong (熊巍)  
**Version:** `v1.6.0` (2026-11-28)  
**License:** Code & Lean 4 proofs under MIT License; manuscripts, figures & documentation under CC-BY-4.0.

---

## Overview

This repository is the complete, self-contained, bit-reproducible scientific archive for the **Continuous Ontology Causal-Growth Framework (连续本体因果生长框架, v1.6)**, strictly formulated in $3+1$ dimensions with zero extra spatial dimensions, zero supersymmetry, and zero hidden parameter smuggling.

### What's New in `v1.6.0`
- **P2-RSG Rideout--Sorkin CSG & $\eta = 1/2$ Selection (`p2_cabinet2_rsg_eta_audit.py`, merged into Paper A):**
  - Exact Rideout--Sorkin (1999) Discrete General Covariance (`0.00`) and Bell Causality (`1.11e-16`), Real-Weighting No-Go ($\theta = 0 \implies \omega_{\mathrm{eff}} \equiv 0$), and Transitive Percolation Myrheim--Meyer dimension audit ($d_{\mathrm{MM}} = 5.33 \to 1.08$, $93\%$ posts at $p = 0.50$ vs. 4D Minkowski $3.98 \pm 0.03$).
  - Exact complex-action angle map $\eta(\theta) = \frac{1}{2}\cot\theta$ and $\Gamma_{\mathrm{CQ}}/\omega_{\mathrm{grav}} = 1/\sin(2\theta)$, proving $\eta = 1/2$ is uniquely locked by three equivalent principles ($\theta = \pi/4$ Wick self-duality $\equiv$ measurement--disturbance equipartition $\equiv$ minimum total CQ entropy production at fixed $G$), plus exact finite-step asymptotics $R_{\min}(s) = 1 + \frac{1}{4}s^2$ and $\theta_{\mathrm{opt}}(s) = \frac{\pi}{4} + \frac{1}{12}s^2$.
- **P4-TraceAction Horizon Bulk-Trace Equipartition & Vainshtein Screening (`p4_cabinet2_trace_action_audit.py`, merged into Paper B):**
  - Zero-free-parameter derivation of $\gamma = 1/6$ from apparent-horizon bulk-trace vs. surface degree-of-freedom equipartition $(N_m - N_{\mathrm{DE}})/N_{\mathrm{sur}} = \frac{1}{2}(\Omega_m - \Omega_{\mathrm{DE}})$ with automatic radiation decoupling ($T^{(r)\mu}{}_\mu \equiv 0 \implies \Omega_{\mathrm{DE}}(z=1000) = 9.33\times 10^{-11}$).
  - Quantitative elimination of local $f(R,T)$ ($\rho_\oplus/\rho_{\mathrm{crit}} = 6.31\times 10^{29}$), conformal $A(\phi)T$ (Vikman + $7{,}180\times$ Cassini violation), and pure disformal coupling ($M_{\mathrm{dis}} = 1.88\,\mathrm{meV}$ vs. $650\,\mathrm{GeV}$ LHC bound).
  - Explicit inverse reconstruction of minimally coupled Horndeski KGB $(V, k_1, k_2, g_3)$ ($\rho/p$ residuals `4.1e-16`), 12-digit cross-verification between Kobayashi--Yamaguchi--Yokoyama (2011) and Bellini--Sawicki (2014) ($\delta Q_s/Q_s = 1.18\times 10^{-15}$, $\delta c_s^2 = 3.84\times 10^{-12}$, $c_s^2 \in [0.24, 0.39]$), and Solar-System nonlinear Vainshtein screening ($r_V = 104.8\,\mathrm{pc}$, Cassini $|\gamma_{\mathrm{PPN}}-1| = 5.67\times 10^{-11}$, LLR $|\delta G/G| = 1.26\times 10^{-16}$, MICROSCOPE $\eta_{\mathrm{EP}} \equiv 0$, GW170817 $c_T \equiv c$).
- **Complete Decoupled Trilogy Manuscripts (`papers/`):**
  - **Paper A** (*PRD / CQG*, `gr-qc`): *Ghost-Free Five-Layer Causal-Set Gravity, Endogenous Discrete-Jump Classical-Quantum Decoherence, and Parameter-Free Falsification Locks* (`PaperA_CausalSet_CQ_Gravity.tex`).
  - **Paper B** (*JCAP / PRD*, `astro-ph.CO`): *Full-Boltzmann CMB, Full-Covariance Supernovae, and Microscopic-Thermodynamic Audit of Open-Bubble Equipartition Dark Energy* (`PaperB_OpenBubble_DarkEnergy.tex`).
  - **Paper C** (*PRD / JHEP*, `hep-ph` / `hep-th`): *Strictly $(3+1)$-Dimensional Chiral Gauge Structure, Connes Singlet $\sigma$ Two-Loop Vacuum Stabilization, and Non-Supersymmetric Pati--Salam Spectral Unification* (`PaperC_3p1D_Spectral_Unification.tex`).

---

## One-Click Full Reproduction (16/16 Checks)

### 1. Python Environment
```bash
pip install -r requirements.txt
```

### 2. Run All 15 Numerical Scripts + Lean 4 Verification
```bash
cd scripts
python run_all_v1_checks.py
```
*(Generates all 14 verdict figures and builds the Lean 4 library; verified results are archived in `VERIFICATION_REPORT.txt`.)*

### 3. Build Lean 4 Proofs Standalone (< 5 seconds)
```bash
cd lean4_formal
lake build
```
Requires Lean 4 `v4.36.0` (managed via `elan` and `lean-toolchain`). Zero external packages or Mathlib download required.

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
│   ├── references.bib (56 verified entries, 0 duplicates)
│   └── OVERLEAF_ARXIV_COMPILE_GUIDE.md
├── docs/
│   └── 连续本体因果生长框架_零水分纲领_v1.6.md
├── scripts/
│   ├── run_all_v1_checks.py (16/16 master harness)
│   ├── (15 independent numerical & Monte Carlo verification scripts)
│   └── data/ (official public Planck/PR4/Pantheon+/DES-Dovekie data + DATA_SOURCES.md)
├── figures/
│   └── (*.png — 14 verified publication-grade figures)
└── lean4_formal/
    ├── lean-toolchain
    ├── lakefile.toml
    ├── ContinuousOntology.lean
    └── ContinuousOntology/*.lean (7 proof & model modules, 0 sorry)
```
