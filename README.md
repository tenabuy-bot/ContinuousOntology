# Continuous Ontology Causal-Growth Framework (v1.7)
### Complete Trilogy Manuscripts, Reproducible Numerical & Monte Carlo Verification (20/20), Four Final "Boss" Audits, Full-Boltzmann Cosmology, Horndeski KGB / Vainshtein Screening, 2-Loop Spectral RGE & Lean 4 Formalization

**Author:** Wei Xiong (熊巍)  
**Version:** `v1.7.0` (2026-11-29)  
**License:** Code & Lean 4 proofs under MIT License; manuscripts, figures & documentation under CC-BY-4.0.

---

## Overview

This repository is the complete, self-contained, bit-reproducible scientific archive for the **Continuous Ontology Causal-Growth Framework (连续本体因果生长框架, v1.7)**, strictly formulated in $3+1$ dimensions with zero extra spatial dimensions, zero supersymmetry, and zero hidden parameter smuggling.

### What's New in `v1.7.0` (four final Boss audits)

- **Boss #1 — Picard–Lefschetz 45° steepest-descent ring fixes $\eta = 1/2$ with zero free parameters (`boss1_lefschetz_thimble_eta_audit.py`, merged into Paper A):**
  Exact trace-preserving CPTP Kraus operators are built for the Lorentzian path integral $\exp[\tfrac{i}{\hbar}(\tfrac{1}{2}K\Phi^{2} - \Phi\hat{M})]$ along the complex contour $\Phi = e^{i\phi}\xi$ and integrated numerically over $5^\circ$–$85^\circ$: trace-preservation error `4.44e-16`, Cauchy contour invariance of the Newtonian phase `1.67e-16`, and the universal trade-off $\Gamma/\omega = 1/\sin(2\phi)$ to `4.44e-16`. The unique ring that removes the quadratic sign problem ($\cos 2\phi = 6.12\times10^{-17}$) locks $\phi = 45^\circ \iff \eta = 0.500000000000$. A discrete symmetric two-body LOCC channel reproduces the Newtonian phase exactly with BMV $4\times4$ PPT negativity `0.00e+00` for $N_j \in [2..32]$; on real $N = 64$ causal sets the 2D Benincasa–Dowker action separates manifold-like orders from Kleitman–Rothschild posets at $17.5\sigma$, and the 45° ring suppresses the KR combinatorial entropy by $1.95\times$ ($\sin 45^\circ |\Delta S_{\mathrm{BD}}| = 1384.6$ vs. $709.8$).
- **Boss #2 — purely forward Johnston retarded propagator $K_R[T^{(m)}]$ non-local trace dynamics (`boss2_johnston_trace_nonlocal_audit.py`, merged into Paper B):**
  Background inversion is replaced by a forward, covariant, non-local ODE evolved against 24 real observables. The massless trace field **NL-1** ($W = -\Box_R^{-1}[\tfrac{8\pi G}{3}(-T^{(m)})]$, $\rho_{\mathrm{DE}} \propto W$, zero free parameters, zero screening mass) hits DESI $\sigma_8 = 0.8128$ ($0.13\sigma$), $S_8 = 0.8080$, $\Delta\mathrm{BIC}_{24} = -9.40$, with $|\delta G/G| = 8.48\times10^{-30}$ at the Cassini orbit. For differential horizon-memory variants **NL-2/NL-3** the same data reject slow memory ($\mu_H \le 4$ gives $\Delta\mathrm{BIC}_{24}$ from $+4$ to $+103$) and bound the fast Markovian relaxation rate at $m_H = \mu_H H \gtrsim 6H$ ($\tau_{\mathrm{eq}} \lesssim 0.17\,H^{-1}$), with $\Delta\mathrm{BIC}_{24} = -8.58, -11.55, -11.94$ at $\mu_H = 6, 10, 15$.
- **Boss #3 — Lean 4 machine proof of KO-6 32-dimensional minimality plus a 2-loop generational scan (`boss3_32d_minimality_ng_audit.py`, merged into Paper C and the Lean library):**
  Two new zero-`sorry` theorems, `p5_connes_32d_minimality` and `p5_dai_freed_min_n4`, prove that inside the KO-6 dimension tower ($\dim_{\mathbb{C}}\mathcal{H}_F = 2n^2$, $N_c = n-1$) only Witten/quaternionic parity and non-Abelian colour confinement are needed to force $n = 4 \Rightarrow 32$ dimensions and $N_c = 3$, with the Dai–Freed $\mathbb{Z}_{16}$ coming out for free (the next even solution jumps to 128 dimensions). An exact Machacek–Vaughn 2-loop SM + CCvS Pati–Salam scan over $N_g = 1\dots9$ narrows the purely 3+1D window from $[3,8]$ to $N_g \in \{3,4,5\}$ ($N_g \ge 6$ loses $SU(2)_L$ asymptotic freedom; $N_g \ge 7$ hits a sub-Planckian 2-loop Landau pole); LHC $gg\to H$ ($9\times$, $113.9\sigma$), the Yukawa Landau pole and LEP $N_\nu$ then lock $N_g = 3$.
- **Boss #4 — strong-field black-hole ASS5 regularised remnants and random Poisson Delaunay torus overlap chiral zero modes (`boss4_bh_strongfield_random_overlap_audit.py`, split across Papers A and C):**
  For Schwarzschild black holes at $\ell_k = 42.12\,\mu$m, the modified operator gives exactly zero horizon/shadow distortion ($\delta r_h/r_S = 0.000$) for M87*, Sgr A*, LIGO $30\,M_\odot$ and $1\,M_\odot$; in the asteroid-mass primordial window the Hawking temperature saturates at $T_{\mathrm{cap}} = 2.16$ K (monopole $K_1$, $M_1 = 2.836\times10^{25}$ g) with a zero-temperature singular-free remnant (bipolar curvature-regular $K_2$: peak $0.97$ K, vanishing smoothly at $M_{\mathrm{ext}} = 5.672\times10^{25}$ g). On five independent random Poisson sprinklings of 2D periodic Delaunay/Voronoi irregular graphs ($N = 85$, no lattice periodicity) times $Q \in \{0,1,2\}$, the Christ–Friedberg–Lee area-weighted overlap operator hits the Atiyah–Singer index **15/15 = 100%** (Voronoi Stokes error $\le 2.43\times10^{-16}$, total flux error $\le 1.07\times10^{-14}$, GW chiral error $\le 5.35\times10^{-14}$, zero-mode chirality $\langle\gamma_5\rangle = -1.0000000000000009$).

---

## Core Archive Contents

1. **Three decoupled, journal-ready LaTeX manuscripts** (`papers/`):
   - **Paper A** (*PRD / CQG*, `gr-qc`): *Ghost-Free Five-Layer Causal-Set Gravity, Endogenous Discrete-Jump Classical-Quantum Decoherence, and Parameter-Free Falsification Locks*.
   - **Paper B** (`astro-ph.CO`): *Full-Boltzmann CMB, Full-Covariance Supernovae, and Microscopic-Thermodynamic Audit of Open-Bubble Equipartition Dark Energy*.
   - **Paper C** (`hep-ph` / `hep-th`): *Strictly (3+1)-Dimensional Chiral Gauge Structure, Connes Singlet $\sigma$ Two-Loop Vacuum Stabilization, and Non-Supersymmetric Pati–Salam Spectral Unification*.
2. **19 independent Python numerical verification & Monte Carlo scripts** (`scripts/`) plus the master harness `run_all_v1_checks.py`, generating **18 publication-grade verdict figures** (`figures/`; the 12 trilogy figures are English-only `DejaVu Sans` artwork for journal submission).
3. **Zero-dependency, zero-`sorry`, zero-custom-axiom Lean 4.36.0 formalization library** (`lean4_formal/`):
   8 modules (`OrderedField`, `Axioms`, `P1_BDOperator`, `P2_CQJumpTradeoff`, `P4_DarkEnergyGSL`, `P5_Anomalies`, `Models`, root `ContinuousOntology`), **122 theorems**, 27 definitions, **0 `sorry`**, **0 custom axioms**, with 22 `#print axioms` kernel audits and the constructive non-vacuousness models (`finChainGrow`, `ExactRat`). `lake build` completes 18/18 jobs.
4. **Master Chinese Technical Archive** (`docs/`): the complete `v1.7` specification with strict three-cabinet segregation (Proved Assets / the four remaining honest open problems / 26 sealed dead ends).

---

## One-Click Full Reproduction (20/20 Checks)

### 1. Python environment
```bash
pip install -r requirements.txt
```

### 2. Run all 19 numerical scripts + the Lean 4 verification
```bash
cd scripts
python run_all_v1_checks.py
```
*(Generates all 18 verdict figures and builds the Lean library; the archived results are in `VERIFICATION_REPORT.txt`.)*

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
│   └── 连续本体因果生长框架_零水分纲领_v1.7.md
├── scripts/
│   ├── run_all_v1_checks.py
│   ├── (19 independent numerical & Monte Carlo verification scripts,
│   │    including the four Boss audits boss1–boss4)
│   └── data/ (official public Planck/PR4/Pantheon+/DES-Dovekie data + DATA_SOURCES.md)
├── figures/
│   └── (*.png — 18 verified publication-grade figures)
└── lean4_formal/
    ├── lean-toolchain
    ├── lakefile.toml
    ├── ContinuousOntology.lean
    └── ContinuousOntology/*.lean (7 proof & model modules, 0 sorry)
```

---

## Scientific Integrity & Honest Open Boundaries

After the four Boss audits, Cabinet 2 of `docs/连续本体因果生长框架_零水分纲领_v1.7.md` lists exactly four remaining frontiers, quoted here rather than hidden:

1. **The purely a priori generation puzzle** — why $N_g = 3$ and not $4$ or $5$, without borrowing LHC/LEP exclusions;
2. **Fully non-linear 4D strong-field classical-quantum gravity** — the $N\to\infty$ phase-transition-free continuum limit of the BD causal-set path integral, and the complete covariant discrete-jump CQ master equation inside the horizon ($r < r_h$);
3. **Non-perturbative chiral weak force on 3+1D Lorentzian random causal sets** — from the 2D random Poisson Delaunay overlap operator to a full 3+1D non-perturbative dynamical $SU(2)_L$ + Dai–Freed $\mathbb{Z}_{16}$ SMG simulation, plus full 2-loop Pati–Salam threshold matching;
4. **Observational and formalisation depth** — full Linux `cobaya + Plik/HiLLiPoP` foreground marginalisation, and the $K_1(k\tau)$ integral plus Boltzmann ODE as continuous-analysis proofs in Mathlib's $\mathbb{R}$.

Kernel-checked Lean theorems establish the stated mathematical propositions; they do not by themselves certify that those propositions are the correct description of nature.
