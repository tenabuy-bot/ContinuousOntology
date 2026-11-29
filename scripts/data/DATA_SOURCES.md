# Public Observational Data Provenance (`data/`)

All observational data files bundled in `data/` are unmodified official public scientific releases, included solely for one-click bit-level reproducibility of `p3_full_cmb_sn_mcmc.py`, `p4_dark_energy_micro_audit.py`, `p4_cabinet2_micro_deepdive.py`, `p4_cabinet2_trace_action_audit.py`, `boss2_johnston_trace_nonlocal_audit.py`, `reef2_cosmology_desi_cmb.py`, and `fsigma8_s8_perturbation.py`. Please cite the original collaborations whenever using these datasets:

1. **Planck 2018 PR3 power spectra** (`Planck2018_TT_full.txt`, `Planck2018_TT_binned.txt`, `Planck2018_TE_binned.txt`, `Planck2018_EE_binned.txt`, `Planck2018_bestfit_theory.txt`)
   - Source: ESA Planck Legacy Archive (`COM_PowerSpect_CMB-*_R3.01.txt`).
   - Citation: Planck Collaboration, *Astron. Astrophys.* **641**, A6 (2020), `doi:10.1051/0004-6361/201833910`.

2. **Planck PR4 (NPIPE) CMB lensing** (`planck_pr4_lensing/*`)
   - Source: `carronj/planck_PR4_lensing` (conservative $8 \le L \le 400$ bandpowers, exact 9 window functions, and the full $9\times 9$ CMB-marginalized covariance matrix).
   - Citation: J. Carron, M. Mirmelstein, and A. Lewis, *JCAP* **09**, 039 (2022), `doi:10.1088/1475-7516/2022/09/039`.

3. **Pantheon+SH0ES type Ia supernovae** (`Pantheon+SH0ES.dat`, `Pantheon+SH0ES_STAT+SYS.cov`)
   - Source: official Pantheon+ DataRelease (`PantheonPlusSH0ES/DataRelease`): 1,590 Hubble-flow SNe Ia with $z_{\mathrm{HD}} > 0.01$ and the full $1590\times 1590$ STAT+SYS covariance.
   - Citation: D. Brout et al., *Astrophys. J.* **938**, 110 (2022), `doi:10.3847/1538-4357/ac8e04`.

4. **DES-SN5YR / DES-Dovekie recalibrated type Ia supernovae** (`DES-Dovekie_HD.csv`, `DES-Dovekie_STAT+SYS.npz`, `DES-Dovekie-SN_Likelihood.py`, `DES_SN5YR_README.md`)
   - Source: official DES-SN5YR / DES-Dovekie public release (1,820 SNe Ia and the full $1820\times 1820$ STAT+SYS inverse covariance).
   - Citation: DES Collaboration, *Astrophys. J. Lett.* **973**, L14 (2024); B. Popovic et al. (DES-Dovekie recalibration), `arXiv:2511.07517` (2025).

5. **DESI DR2 BAO, SDSS/eBOSS DR16 RSD, DESI DR1 FS $\sigma_8$, and KiDS-Legacy 2025 $S_8$**
   - Encoded verbatim from the published tables inside `reef2_cosmology_desi_cmb.py`, `fsigma8_s8_perturbation.py`, `p4_dark_energy_micro_audit.py`, `p4_cabinet2_micro_deepdive.py`, and `boss2_johnston_trace_nonlocal_audit.py`.
   - Citations: DESI Collaboration (`arXiv:2503.14738`, 2025); Alam et al., *Phys. Rev. D* **103**, 083533 (2021).
