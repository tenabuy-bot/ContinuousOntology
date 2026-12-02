# -*- coding: utf-8 -*-
"""
Continuous Ontology Causal-Growth Framework — Production Linux Cobaya Theory Bridge (P22):
Exact zero-extra-parameter forward-causal nonlocal Johnston trace dark energy (NL-3, γ=1/6, μ_H=10)
and Markov horizon-equipartition (P-I, γ=1/6) dark energy equation-of-state injector for CAMB + Cobaya.

Usage on Linux HPC (with cobaya + planck_2018_highl_plik / planck_NPIPE_highl_CamSpec / HiLLiPoP installed):
    cobaya-run interfaces/cobaya_nl3_plik_hillipop.yaml

Can also be imported standalone in Python (without Cobaya installed) to generate exact w(a) tables
and run official CAMB DarkEnergyPPF spectra directly.
"""

import math
import numpy as np
from scipy.interpolate import interp1d

X_INI = math.log(1e-6)
N_STEP = 360
X_GRID = np.linspace(X_INI, 0.0, N_STEP + 1)
DX = (0.0 - X_INI) / N_STEP
A_GRID = np.exp(X_GRID)
A_MID = np.exp(X_GRID[:-1] + 0.5 * DX)
A_TAB_CAMB = np.concatenate([
    np.geomspace(1e-4, 0.05, 70, endpoint=False),
    np.linspace(0.05, 1.0, 200),
])


def compute_nl3_w_table(Om, Ode0, Or, mu_H=10.0, gamma_lock=1.0 / 6.0):
    """
    Zero-extra-parameter pure-forward retarded Johnston NL-3 causal-set dark energy ODE:
        Ψ'' + (3 + H'/H) Ψ' + μ_H^2 Ψ = Ω_m - Ω_DE,   w(a) = -1 - γ μ_H^2 Ψ(a),
    integrated strictly forward from a_ini = 1e-6 with retarded initial conditions Ψ(a_ini)=Ψ'(a_ini)=0.
    Returns (a_tab, w_tab) ready for camb.dark_energy.DarkEnergyPPF.set_w_a_table(a_tab, w_tab).
    """
    rm_g = Om * (A_GRID**-3)
    rr_g = Or * (A_GRID**-4)
    rm_m = Om * (A_MID**-3)
    rr_m = Or * (A_MID**-4)
    mu2 = float(mu_H)**2
    ln_target = math.log(max(Ode0, 1e-12))
    ln_r0 = ln_target - 3.0 * gamma_lock * 6.0

    def shoot(lr0):
        psi, psip, lnr = 0.0, 0.0, lr0
        out_psi = np.empty(N_STEP + 1)
        out_lnr = np.empty(N_STEP + 1)
        out_psi[0] = 0.0
        out_lnr[0] = lnr

        def deriv(rm, rr, p, pp, lr):
            rde = math.exp(lr) if lr < 50.0 else math.exp(50.0)
            E2 = rr + rm + rde
            dlr = 3.0 * gamma_lock * mu2 * p
            Hp_H = 0.5 * (-4.0 * rr - 3.0 * rm + rde * dlr) / E2
            ppp = (rm / E2 - rde / E2) - (3.0 + Hp_H) * pp - mu2 * p
            return pp, ppp, dlr

        for i in range(N_STEP):
            k1 = deriv(rm_g[i], rr_g[i], psi, psip, lnr)
            k2 = deriv(rm_m[i], rr_m[i], psi + 0.5 * DX * k1[0], psip + 0.5 * DX * k1[1], lnr + 0.5 * DX * k1[2])
            k3 = deriv(rm_m[i], rr_m[i], psi + 0.5 * DX * k2[0], psip + 0.5 * DX * k2[1], lnr + 0.5 * DX * k2[2])
            k4 = deriv(rm_g[i + 1], rr_g[i + 1], psi + DX * k3[0], psip + DX * k3[1], lnr + DX * k3[2])
            psi += (DX / 6.0) * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0])
            psip += (DX / 6.0) * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1])
            lnr += (DX / 6.0) * (k1[2] + 2.0 * k2[2] + 2.0 * k3[2] + k4[2])
            out_psi[i + 1] = psi
            out_lnr[i + 1] = lnr
        return out_psi, out_lnr

    p0, y0 = shoot(ln_r0)
    f0 = y0[-1] - ln_target
    if abs(f0) > 1e-11:
        ln_r1 = ln_r0 - f0
        for _ in range(12):
            p1, y1 = shoot(ln_r1)
            f1 = y1[-1] - ln_target
            if abs(f1) < 1e-10:
                p0, y0 = p1, y1
                break
            denom = f1 - f0
            step = f1 * (ln_r1 - ln_r0) / denom if abs(denom) > 1e-14 else f1
            ln_r0, f0, p0, y0 = ln_r1, f1, p1, y1
            ln_r1 -= max(min(step, 4.0), -4.0)

    w_grid = -1.0 - gamma_lock * mu2 * p0
    spl = interp1d(X_GRID, np.clip(w_grid, -2.0, -0.2), kind="cubic", fill_value="extrapolate")
    w_tab = np.clip(spl(np.log(A_TAB_CAMB)), -2.0, -0.2)
    return A_TAB_CAMB.copy(), w_tab


def build_camb_params_nl3(H0=68.2, ombh2=0.02242, omch2=0.1193, tau=0.054,
                          As=2.10e-9, ns=0.9649, mnu=0.06, mu_H=10.0, gamma_lock=1.0 / 6.0):
    """Build an official CAMBparams instance with NL-3 DarkEnergyPPF injected cleanly."""
    import camb
    from camb import dark_energy

    h = H0 / 100.0
    Om_nu = (mnu / 93.14) / (h * h)
    Om = (ombh2 + omch2) / (h * h) + Om_nu
    Or = 4.1834e-5 / (h * h)
    Ode0 = 1.0 - Om - Or
    a_tab, w_tab = compute_nl3_w_table(Om, Ode0, Or, mu_H=mu_H, gamma_lock=gamma_lock)

    pars = camb.CAMBparams()
    pars.set_cosmology(H0=H0, ombh2=ombh2, omch2=omch2, mnu=mnu, omk=0.0, tau=tau)
    pars.InitPower.set_params(As=As, ns=ns, r=0.0)
    de = dark_energy.DarkEnergyPPF()
    de.set_w_a_table(a_tab, w_tab)
    pars.DarkEnergy = de
    pars.set_for_lmax(2500, lens_potential_accuracy=1)
    return pars, a_tab, w_tab


# Optional Cobaya external Theory wrapper (activates seamlessly on Linux HPC when cobaya is installed)
try:
    from cobaya.theory import Theory

    class NL3DarkEnergyBridge(Theory):
        """Drop-in Cobaya Theory provider supplying (a_tab, w_tab) to CAMB DarkEnergyPPF."""
        mu_H: float = 10.0
        gamma_lock: float = 1.0 / 6.0

        def get_requirements(self):
            return {"H0": None, "ombh2": None, "omch2": None, "mnu": None}

        def calculate(self, state, want_derived=True, **params_values_dict):
            H0 = self.provider.get_param("H0")
            ombh2 = self.provider.get_param("ombh2")
            omch2 = self.provider.get_param("omch2")
            mnu = self.provider.get_param("mnu")
            h = H0 / 100.0
            Om = (ombh2 + omch2) / (h * h) + (mnu / 93.14) / (h * h)
            Or = 4.1834e-5 / (h * h)
            Ode0 = 1.0 - Om - Or
            a_tab, w_tab = compute_nl3_w_table(Om, Ode0, Or, mu_H=self.mu_H, gamma_lock=self.gamma_lock)
            state["nl3_w_table"] = (a_tab, w_tab)
            if want_derived:
                state["derived"] = {"w0_nl3": float(w_tab[-1])}
except ImportError:
    NL3DarkEnergyBridge = None
