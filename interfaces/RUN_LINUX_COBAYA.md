# Linux Cloud / HPC Execution Guide: Full-Foreground Planck `Plik` / PR4 `HiLLiPoP` + DESI + Pantheon+ `Cobaya` MCMC for NL-3 Dark Energy

This guide takes you from a fresh Ubuntu 22.04/24.04 cloud VM (16–32 vCPUs recommended, e.g. 4 MPI chains × 4 OpenMP threads) to publication-ready, foreground-marginalized `Cobaya` posterior chains comparing **zero-extra-parameter NL-3** ($\gamma = 1/6, \mu_H = 10$) against **flat $\Lambda$CDM** on the identical official likelihoods.

---

## Step 1. Provision Environment (~5 min)

```bash
# On Ubuntu 22.04 / 24.04 Linux
sudo apt-get update && sudo apt-get install -y build-essential gfortran openmpi-bin libopenmpi-dev git wget

# Create isolated Python 3.11 virtual environment (or conda env)
python3 -m venv ~/cobaya_env
source ~/cobaya_env/bin/activate
pip install --upgrade pip
pip install numpy scipy matplotlib pyyaml camb mpi4py cobaya getdist
```

## Step 2. Clone Repository & Run Local Pre-Flight Check (~10 s)

```bash
git clone https://github.com/tenabuy-bot/ContinuousOntology.git
cd ContinuousOntology
python interfaces/verify_cobaya_setup.py
```

Expected output:
```text
[1/3] NL-3 ODE table OK: w_0 = -0.9371, z_cross = 0.305, points = 270
[2/3] CAMB 2.0.5 PPF OK: TT_peak1 = 5758.2 uK^2, sigma8 = 0.8156, r_drag = 147.23 Mpc
[3/3] Cobaya YAML parsed cleanly with PyYAML ✅
PRE-FLIGHT PASS
```

## Step 3. Install Official Planck, DESI & Pantheon+ Likelihood Packages (~10–20 min, ~5 GB disk)

```bash
mkdir -p ~/cobaya_packages
cobaya-install interfaces/cobaya_nl3_plik_hillipop.yaml -p ~/cobaya_packages
```

*(Optional PR4 `HiLLiPoP` upgrade: `pip install planck-2020-hillipop` and swap `planck_2018_highl_plik.TTTEEE` to `planck_2020_hillipop.TTTEEE` inside `interfaces/cobaya_nl3_plik_hillipop.yaml`.)*

## Step 4. Run 4-Chain MPI Production MCMC (NL-3 + Matched Flat $\Lambda$CDM Baseline)

Always run **BOTH** NL-3 and a matched flat $\Lambda$CDM baseline on the exact same `Cobaya` likelihood versions so $\Delta\chi^2$ and $\Delta\mathrm{BIC}$ are apples-to-apples!

```bash
export OMP_NUM_THREADS=4
export PYTHONPATH=$PWD:$PYTHONPATH

# 1) Run zero-extra-parameter NL-3 (gamma=1/6, mu_H=10)
mpirun -n 4 cobaya-run interfaces/cobaya_nl3_plik_hillipop.yaml -p ~/cobaya_packages

# 2) Run matched flat LambdaCDM baseline (create minimal baseline yaml on the fly)
python - << 'EOF'
import yaml
cfg = yaml.safe_load(open("interfaces/cobaya_nl3_plik_hillipop.yaml"))
cfg["theory"] = {"camb": cfg["theory"]["camb"]}
cfg["output"] = "chains/lcdm_plik_desi_pantheon"
yaml.safe_dump(cfg, open("interfaces/cobaya_lcdm_baseline.yaml", "w"), sort_keys=False)
EOF
mpirun -n 4 cobaya-run interfaces/cobaya_lcdm_baseline.yaml -p ~/cobaya_packages
```

*Typical runtime on a 16-vCPU AMD EPYC / Intel Xeon cloud instance: ~6–12 hours per run to reach Gelman–Rubin $R - 1 < 0.01$.*

## Step 5. Extract Official $\Delta\chi^2$, $\Delta\mathrm{BIC}$, & GetDist Triangle Plots

```bash
python - << 'EOF'
from getdist import loadMCSamples
from getdist import plots
import numpy as np

s_lcdm = loadMCSamples("chains/lcdm_plik_desi_pantheon", settings={"ignore_rows": 0.3})
s_nl3  = loadMCSamples("chains/nl3_plik_desi_pantheon",  settings={"ignore_rows": 0.3})

chi2_lcdm = 2.0 * np.min(s_lcdm.loglikes)
chi2_nl3  = 2.0 * np.min(s_nl3.loglikes)
print(f"Flat LCDM min chi2 = {chi2_lcdm:.2f}")
print(f"NL-3      min chi2 = {chi2_nl3:.2f}")
print(f"Delta chi2 (= Delta BIC, 0 extra params) = {chi2_nl3 - chi2_lcdm:+.2f}")

for name, s in [("LCDM", s_lcdm), ("NL-3", s_nl3)]:
    print(f"\n--- {name} ---")
    for p in ["H0", "omegam", "sigma8"]:
        print(" ", s.getInlineLatex(p, limit=1))

g = plots.get_subplot_plotter()
g.triangle_plot([s_lcdm, s_nl3], ["H0", "omegam", "sigma8"], filled=True,
                legend_labels=[r"Flat $\Lambda$CDM", r"NL-3 ($\gamma=1/6, \mu_H=10$)"])
g.export("chains/cobaya_nl3_vs_lcdm_triangle.pdf")
print("Saved chains/cobaya_nl3_vs_lcdm_triangle.pdf")
EOF
```

## Scientific Discipline Note
Report the exact full-foreground `Cobaya` $\Delta\chi^2$ and posteriors honestly in `PaperB_JCAP_NonlocalDarkEnergy.tex` regardless of whether $\Delta\mathrm{BIC}$ strengthens, weakens, or vanishes once full Planck `Plik`/`HiLLiPoP` nuisance covariances are marginalized.
