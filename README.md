# Continuous Ontology Causal-Growth Framework (v2.0)
### P1–P13 Complete: 28/28 Machine-Checked Assets — Cauchy-Horizon Mass Inflation, Dynamical 4D SU(2) Overlap Monte Carlo, 256×256 ℤ₁₆ Symmetry-Protected Mass Generation, and a 124-Theorem Sorry-Free Lean 4 Formalization

**Author:** Wei Xiong (熊巍)  
**Version:** `v2.0.0` (2026-11-29)  
**License:** Code & Lean 4 proofs under MIT License; manuscripts, figures & documentation under CC-BY-4.0.

---

## Overview

Complete, self-contained, bit-reproducible archive of the Continuous Ontology Causal-Growth Framework, version 2.0 — the release the author designates as the public face of the programme. Strictly (3+1)-dimensional: no extra spatial dimensions, no supersymmetry, and no free parameters absorbed by post-hoc fitting. Everything reported below was executed on 2026-11-29 and is reproducible from the deposited files.

### What's New in `v2.0.0`

- **P11 — the a-priori generation audit, with two new machine-checked Lean theorems.** `p11_ng3_priori_mystery_audit.py` refuses to borrow the LHC gg→H or the LEP N_ν counts and attacks N_g from pure 3+1D mathematics: the full 2-loop CCvS Pati–Salam RGE with the two bidoublets Φ(1,2,2) that real CKM mixing forces gives b_2L^{(1L)}(5,2) = 0 but B_2L^{PS} = (+37.50, +45.00, +6.00) > 0, flipping the two-loop effective coefficient to +0.2322 and destroying SU(2)_L asymptotic freedom at N_g = 5. This is machine-proved by two new zero-`sorry` Lean theorems (`p11_ps_2bidoublet_ng_le_4`, `p11_pure_qft_ng_window_3_or_4`), narrowing the purely 3+1D window to N_g ∈ {3,4}. The audit also shows the 32N_g × 32N_g associative Connes triple is blind between 3 and 4 (KO-6 and 0/1-order residuals 2.56e-15 to 2.06e-14), and locates the exact watershed in the exceptional Jordan algebra h_n(O): the Jordan-identity residual stays at 5.41e-17 / 4.79e-17 for n = 2,3 and jumps by 1.09e15× to 5.22e-02 at n = 4.
- **P12 — Cauchy-horizon mass inflation: non-linear Ori ODE plus a true 2D double-null PDE.** `p12_cauchy_horizon_mass_inflation_audit.py` confronts the inner-horizon instability instead of papering over it. The exact non-linear Ori two-stream ODE with a real Price tail (L_in ∝ v^-12) reproduces the analytic slope |κ_-| - 12/v = 0.51316 to 0.64% with a 1.72e9× mass amplification; the degenerate inner core (κ_- ≡ 0, verified to 1.11e-13) stays bounded at 1.0238×. A genuine 2D double-null Einstein-scalar characteristic PDE on a 180×180 grid shows strict second-order convergence (order 2.08) and a 3.83e2× non-linear mass-inflation wall for colliding scalar pulses, while the κ_- ≡ 0 core stays flat at 1.22×. A red-team check then rules out the hope that weak-field CQ noise blocks inflation: Γ_MI = 2.43e16 – 1.96e21 s^-1 exceeds c/ℓ_k = 7.12e12 Hz by up to 18 orders of magnitude.
- **P13 — dynamical 4D SU(2) Monte Carlo overlap, 3+1D Lorentzian SJ vacuum, and the 256×256 ℤ₁₆ SMG.** `p13_lorentzian_causalset_su2_mc_smg_audit.py` delivers three machine-checked pillars. (a) A dynamical non-Abelian SU(2) Yang–Mills Monte Carlo on a 4D random periodic Delaunay/Voronoi T^4 (N = 140, 10,249 4-simplices, 2,650 links, 9,200 triangles; 4D Stokes 4.49e-17, local gauge invariance 8.67e-18) with exact unit-quaternion Creutz–Kennedy–Pendleton heat-bath over β ∈ [0.2, 14.0]; the fixed-topology Z_{Q=+1} sector survives 5/5 frames at Ind = -1, n_zero = 1, GW < 1.81e-14 while the unconstrained ensemble tunnels away. (b) A true 3+1D Lorentzian Minkowski causal diamond SU(2)_L Sorkin–Johnston vacuum with no Wick rotation (N = 140, 1,143 causal pairs, d_MM = 3.808) with exactly zero spacelike leakage (0.00e+00) and 8.88e-15 gauge covariance. (c) An exact 256×256 many-body diagonalisation of the 16-Weyl Dai–Freed ℤ₁₆ Hamiltonian: the single-generation vacuum is gapped and unique (deg = 1, E_0 = -28g, ΔE_SMG = 14.0 g) with all 120 bilinear condensates vanishing at 5.00e-16 and no Higgs breaking, while deleting ν_R or using any N_W ∈ {4,6,10,12,14} collapses the gap to 0.00 g.

---

## Core Archive Contents

1. **Three decoupled, journal-ready LaTeX manuscripts** (`papers/`): Paper A (*gr-qc*), Paper B (*astro-ph.CO*) and Paper C (*hep-ph/hep-th*), plus `references.bib` and an Overleaf/arXiv compile guide.
2. **27 independent Python numerical verification & Monte Carlo scripts** (`scripts/`) plus the master harness `run_all_v1_checks.py`, generating **26 publication-grade verdict figures** (`figures/`; the trilogy figures are English-only `DejaVu Sans` artwork).
3. **Zero-dependency, zero-`sorry`, zero-custom-axiom Lean 4.36.0 formalization library** (`lean4_formal/`): 8 modules, **124 theorems**, 28 definitions, **0 `sorry`**, **0 custom axioms**, with 24 `#print axioms` kernel audits and the constructive non-vacuousness models (`finChainGrow`, `ExactRat`). `lake build` completes 18/18 jobs.
4. **Master Chinese Technical Archive** (`docs/`): the complete specification with strict three-cabinet segregation (proved assets / 3 remaining honest open problems / 32 sealed dead ends).

---

## One-Click Full Reproduction (28/28 Checks)

### 1. Python environment
```bash
pip install -r requirements.txt
```

### 2. Run all 27 numerical scripts + the Lean 4 verification
```bash
cd scripts
python run_all_v1_checks.py
```
*(Generates all 26 verdict figures and builds the Lean library; the archived results are in `VERIFICATION_REPORT.txt`.)*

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
│   └── 连续本体因果生长框架_零水分纲领_v2.0.md
├── scripts/
│   ├── run_all_v1_checks.py
│   ├── (27 independent numerical & Monte Carlo verification scripts)
│   └── data/ (official public Planck/PR4/Pantheon+/DES-Dovekie data + DATA_SOURCES.md)
├── figures/
│   └── (*.png — 26 verified publication-grade figures)
└── lean4_formal/
    ├── lean-toolchain
    ├── lakefile.toml
    ├── ContinuousOntology.lean
    └── ContinuousOntology/*.lean (7 proof & model modules, 0 sorry)
```

---

## Scientific Integrity & Honest Open Boundaries

Cabinet 2 of the specification lists what is still open, quoted here rather than hidden:

1. the last bit of the pure-mathematics N_g = 3 versus 4 selection: a rigorous bridge from the non-associative exceptional Jordan algebra h_3(O) (Albert–Jordan–von Neumann stops at n = 3) to a chiral three-generation SU(2)_L causal-set action;
2. the exascale boundary: (a) deciding from microscopic discrete causal-set dynamics whether a macroscopic black-hole interior relaxes to the κ_- ≡ 0 core or terminates at K ~ ℓ_P^-4, together with the N → ∞ thermodynamic limit of the full 4D non-linear BD path integral; (b) extending the single-point 256×256 non-perturbative 16-Weyl SMG to multi-vertex 256^N dynamical 3+1D Lorentzian fermion bags with an SU(2)_L gauge path integral (exponential wall plus the real-time sign problem);
3. the engineering interface: Linux `cobaya + Plik/HiLLiPoP` foreground marginalisation and the K_1(kτ) / Boltzmann continuous-analysis proofs in Mathlib's ℝ.

Kernel-checked Lean theorems establish the stated mathematical propositions; they do not by themselves certify that those propositions are the correct description of nature.
