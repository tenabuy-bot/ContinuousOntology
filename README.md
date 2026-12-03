> **Repository state (2026-12-03).** This tree includes the P23 module and the submission/CI kit
> (Lean 134 theorems / 33 kernel audits), which are **not yet in the archived Zenodo release**.
> The archived version of record is **v3.0**: https://doi.org/10.5281/zenodo.24627025 .
> `SHA256SUMS.txt` in this repository is regenerated for the repository tree; the archive's own
> manifest travels inside the Zenodo zip.

[![CI](https://github.com/tenabuy-bot/ContinuousOntology/actions/workflows/verify.yml/badge.svg)](https://github.com/tenabuy-bot/ContinuousOntology/actions/workflows/verify.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24627025.svg)](https://doi.org/10.5281/zenodo.24627025)
[![ORCID](https://img.shields.io/badge/ORCID-0009--0003--1484--4984-a6ce39.svg)](https://orcid.org/0009-0003-1484-4984)

# Continuous Ontology Causal-Growth Framework — Official v3.1 Release (P1–P23 Full-Universe + Purified Potential Edition)

**Author:** Wei Xiong (熊巍)  
**Release Date:** 2026-12-02  
**Live Machine Verification:** **38/38 PASS** (`1513.8s` total wall time: 37 Python audit scripts + 36 publication-grade figures + 3 live-verified production engineering interfaces + Lean 4.36.0 with **33 `#print axioms`** and **zero `sorryAx`**)

## What Is New in v3.1 (P23 + Purified Theory Dictionary v2.0)
- **Lean 4.36.0 (`P23_CausalPotentialCoherence.lean`, 29 -> 33 `#print axioms`):** Machine-proves Lorentzian maximal-chain super-additivity (`L_max(x,z) >= L_max(x,y) + L_max(y,z)`), strict irreversible monotonicity, an explicit 4-event causal-diamond counterexample refuting shortest-chain proper time (`1 < 3`), and the irremovable gravitational decoherence floor (`Gamma_total >= E_G/hbar > 0` for all `eta > 0`).
- **P23 Live Quantitative Audit (`p23_causal_potential_coherence_eotwash_audit.py`):**
  1. 4D Minkowski diamonds (`N=64..1024`) confirm Brightwell–Gregory scaling `L_max ~ N^0.271` (analytic `N^{1/4}`, `97.9%` strict super-additivity) vs `L_min == 1` collapse;
  2. Exact Baumgratz–Cramer–Plenio relative entropy of coherence `C_rel(rho) = S(rho || rho_diag)` decays strictly monotonically under P2 gravitational pointer-basis dephasing (while reversed `S(rho_diag || rho)` diverges to `+inf` on pure states), confirming dual D1 (imaginary oscillation + real dissipation) dynamics;
  3. Quantifies the dark-energy/CKN holographic twin scale (`lambda_Lambda = 87.24 um`, ratio `2.071`), proves the Eot-Wash 2020 positive-Yukawa wrong-sign blind spot (`alpha_best = 0.0` for `alpha >= 0`), and honestly corrects the signed Yukawa equivalent scale to `27.48 um` (not `7.1 um` noise);
  4. Maps the irremovable optomechanical metrology ceiling (`100 nm` diamond `2.11e5 s` vs BMV `10^-14 kg` diamond `0.455 s`) and proves Casimir force dominates ASS5 micro-gravity by `2.55e4x` (`20 um`) to `1.68e6x` (`5 um`), formally quarantining micro-gravity bearings and room-temperature gravity-shielded qubits in Cabinet 3.
- **Purified Theory Dictionary (`docs/连续本体因果生长框架_理论大辞典_v2.0.md`) & Master Manifesto (`v3.1.md`):** Preserves all valid worldview pedagogy, Double-Ruler Principle, and strict Anti-Pseudo-Reduction Firewall while repairing all 5 red-team bugs.

## Standalone Reproduction
```bash
cd scripts
python run_all_v1_checks.py
```
