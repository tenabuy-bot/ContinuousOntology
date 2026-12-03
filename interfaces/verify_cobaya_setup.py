# -*- coding: utf-8 -*-
"""
Pre-flight verification script for the Linux Cobaya + CAMB 2.0.5 NL-3 dark-energy pipeline.
Run locally (Windows/Linux) before launching MPI chains on a Linux cluster.
"""

import os
import sys
import numpy as np

THIS_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(THIS_DIR)
if ROOT_DIR not in sys.path:
    sys.path.insert(0, ROOT_DIR)

import camb
from interfaces.nl3_camb_theory import compute_nl3_w_table, build_camb_params_nl3


def main():
    print("=" * 80)
    print("Pre-flight Check: interfaces/nl3_camb_theory.py + cobaya_nl3_plik_hillipop.yaml")
    print("=" * 80)

    # 1. Verify NL-3 forward causal ODE table (gamma = 1/6, mu_H = 10)
    a_tab, w_tab = compute_nl3_w_table(Om=0.305, Ode0=0.69491, Or=9.0e-5, mu_H=10.0, gamma_lock=1.0 / 6.0)
    assert np.all(np.isfinite(a_tab)) and np.all(np.isfinite(w_tab))
    assert a_tab[0] <= 1e-4 and abs(a_tab[-1] - 1.0) < 1e-12
    assert -1.0 < float(w_tab[-1]) < -0.85
    # Verify smooth phantom-divide crossing w(a) = -1 around z_cross ~ 0.30
    cross_idx = np.where(np.diff(np.sign(w_tab + 1.0)) > 0)[0]
    assert len(cross_idx) == 1, f"Expected single phantom crossing, found {len(cross_idx)}"
    z_cross = 1.0 / float(a_tab[cross_idx[0]]) - 1.0
    print(f"  [1/3] NL-3 ODE table OK: w_0 = {w_tab[-1]:.4f}, z_cross = {z_cross:.3f}, points = {len(a_tab)}")

    # 2. Live CAMB 2.0.5 DarkEnergyPPF full CMB + matter power check
    pars, _, _ = build_camb_params_nl3(H0=68.2, ombh2=0.02242, omch2=0.1193, tau=0.054, As=2.10e-9, ns=0.9649)
    pars.set_matter_power(redshifts=[0.0], kmax=2.0)
    res = camb.get_results(pars)
    cls = res.get_cmb_power_spectra(pars, CMB_unit="muK")["total"]
    s8 = float(res.get_sigma8_0())
    rdrag = float(res.get_derived_params()["rdrag"])
    tt_peak1 = float(np.max(cls[100:350, 0]))
    assert np.all(np.isfinite(cls)) and 5000.0 < tt_peak1 < 6500.0
    assert 0.78 < s8 < 0.86 and 144.0 < rdrag < 150.0
    print(f"  [2/3] CAMB {camb.__version__} PPF OK: TT_peak1 = {tt_peak1:.1f} uK^2, sigma8 = {s8:.4f}, r_drag = {rdrag:.2f} Mpc")

    # 3. Validate Cobaya YAML file structure (and parse with PyYAML if installed)
    yaml_path = os.path.join(THIS_DIR, "cobaya_nl3_plik_hillipop.yaml")
    assert os.path.exists(yaml_path), f"Missing {yaml_path}"
    yaml_txt = open(yaml_path, "r", encoding="utf-8").read()
    for req in ["theory:", "likelihood:", "planck_2018_highl_plik.TTTEEE", "bao.desi_2024_bao_all", "sn.pantheonplus", "sampler:"]:
        assert req in yaml_txt, f"Missing required YAML block: {req}"
    try:
        import yaml
        cfg = yaml.safe_load(yaml_txt)
        assert isinstance(cfg, dict) and "theory" in cfg and "likelihood" in cfg and "params" in cfg
        print("  [3/3] Cobaya YAML parsed cleanly with PyYAML ✅")
    except ImportError:
        print("  [3/3] Cobaya YAML structural check OK (install pyyaml/cobaya on Linux HPC for MCMC)")

    print("PRE-FLIGHT PASS: Ready for Linux MPI `mpirun -n 4 cobaya-run interfaces/cobaya_nl3_plik_hillipop.yaml`")


if __name__ == "__main__":
    main()
