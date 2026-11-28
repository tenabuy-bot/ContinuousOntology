# -*- coding: utf-8 -*-
"""
连续本体论 · 宇宙学微扰防弹检验脚本：
计算线性结构增长率 f*sigma8(z) 与弱引力透镜聚类振幅 S8，
对比 SDSS/BOSS/eBOSS DR16 共识 RSD 数据、DESI DR1 Full-Shape (2024)、
以及 Planck 2018 / KiDS-Legacy 2025 / DES Y3 / HSC Y3 的 S8 实测数据。

检验全部 5 个模型（全部锚定在 Planck 2018 CMB 相同的原初扰动振幅 A_s，零作弊！）：
  0. 标准平直 ΛCDM (Planck 2018 基准 & DESI+Planck 联合最佳点)
  1. 旧稿 P4 追踪子 (w0 = -0.909, wa = -0.016)
  2. 路 3 开放泡 · 分支 P-I (物质独立守恒，基底直接驱动暗能量，1 参 gamma)
  3. 路 3 开放泡 · 分支 P-II (暗物质与真空张力直接交换 IDE，纯测地线无第五力，1 参 gamma_IDE)
  4. 标杆 DESI CPL (2 参 w0 = -0.447, wa = -1.648)
"""

import math
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import minimize

# 复用已校准至 CAMB 精度的背景引擎与真实观测数据
import reef2_cosmology_desi_cmb as cosmo

# ============================================================
# 1. 真实观测数据：SDSS/BOSS/eBOSS DR16 RSD (Alam et al. 2021, PRD 103, 083533 Table III)
# ============================================================
RSD_DATA = [
    ("SDSS MGS",   0.15, 0.530, 0.160),
    ("BOSS LOWZ",  0.38, 0.500, 0.047),
    ("BOSS CMASS", 0.51, 0.455, 0.039),
    ("eBOSS LRG",  0.70, 0.448, 0.043),
    ("eBOSS ELG",  0.85, 0.315, 0.095),
    ("eBOSS QSO",  1.48, 0.462, 0.045),
]

# 弱引力透镜与全形聚类 S8 实测汇总 (2022-2025)
S8_OBS = {
    "Planck 2018 (CMB)":         (0.832, 0.013),
    "DESI DR1 FS+BAO+CMB (2024)":(0.8196, 0.0085), # Om=0.3056+-0.0049, sig8=0.8121+-0.0053 => S8=0.8196
    "KiDS-Legacy DR5 (2025)":    (0.815, 0.0185),  # 0.815 +0.016/-0.021
    "DES Y3 (2022, opt)":        (0.772, 0.017),
    "HSC Y3 (2023)":             (0.776, 0.0325),
}

# ============================================================
# 2. Eisenstein-Hu (1998) 无摆动物质转移函数 T(k) 计算相对 sigma8 标度
#    保证不同 (H0, Om, wb) 之间在固定原初振幅 A_s 下的 sigma8(z=0) 严格准确!
# ============================================================
def sigma8_transfer_integral(H0, Om_early_eff, wb, ns=0.9649):
    """
    计算固定原初幂谱 A_s 下，k 空间转移函数与顶帽窗函数积分的平方根:
      I_8 = sqrt( int dk/k * k^(3+ns) * T^2(k) * W^2(k * R8) )
    使用 Eisenstein & Hu (1998) zero-baryon / effective-shape 转移函数 (精度 ~1% 内用于比值完全足够!)
    """
    h = H0 / 100.0
    wm = Om_early_eff * h**2
    fb = wb / wm
    # 有效形状参数 Gamma_eff (Eisenstein & Hu 1998 Eq. 30-31)
    s_eh = 44.5 * math.log(9.83 / wm) / math.sqrt(1.0 + 10.0 * wb**0.75)
    alpha_G = 1.0 - 0.328 * math.log(431.0 * wm) * fb + 0.38 * math.log(22.3 * wm) * fb**2
    R8 = 8.0 / h  # Mpc

    def integrand(lnk):
        k = math.exp(lnk)
        gamma_eff = wm * (alpha_G + (1.0 - alpha_G) / (1.0 + (0.43 * k * s_eh)**4))
        q = k * (2.7255 / 2.7)**2 / gamma_eff
        L0 = math.log(2.0 * math.e + 1.8 * q)
        C0 = 14.2 + 731.0 / (1.0 + 62.5 * q)
        T_k = L0 / (L0 + C0 * q**2)
        x = k * R8
        if x < 1e-3:
            W = 1.0 - x**2 / 10.0
        else:
            W = 3.0 * (math.sin(x) - x * math.cos(x)) / (x**3)
        return (k**(3.0 + ns)) * (T_k**2) * (W**2)

    val, _ = quad(integrand, math.log(1e-4), math.log(50.0), epsrel=1e-6, limit=150)
    return math.sqrt(val)

# ============================================================
# 3. 精确求解亚视界线性增长方程 d^2 delta / d(lna)^2 + ... = 0
# ============================================================
def solve_linear_growth(H0, Om0, wb, bg_func, a_ini=1e-3):
    """
    bg_func(a) 返回 (E^2(a), Om_a, dlnE_dlna)
    在 ln(a) 坐标下，标准亚视界测地线增长方程:
      delta'' + (2 + dlnE/dlna) * delta' - (3/2) * Omega_m(a) * delta = 0
      (其中撇号表示 d/d(lna)!)
    验证：d/dt = H d/d(lna) => d^2/dt^2 = H^2 d^2/d(lna)^2 + H (dH/d(lna)) d/d(lna)
    代入 ddot_delta + 2 H dot_delta - (3/2) H^2 Om(a) delta = 0:
      H^2 [ delta'' + (2 + dlnH/d(lna)) delta' - (3/2) Om(a) delta ] = 0  (严格精确!)
    初始条件在深度物质主导期 a_ini = 1e-3: delta(a_ini) = a_ini, d(delta)/d(lna) = a_ini.
    """
    lna_ini = math.log(a_ini)

    def rhs(lna, y):
        d, dp = y
        a = math.exp(lna)
        E2, Om_a, dlnE = bg_func(a)
        dpp = -(2.0 + dlnE) * dp + 1.5 * Om_a * d
        return [dp, dpp]

    sol = solve_ivp(rhs, [lna_ini, 0.0], [a_ini, a_ini], method='RK45', dense_output=True, rtol=1e-8, atol=1e-12)

    # 归一化到 a_ini 处 D(a)/a_ini，以便严格按相同原初振幅 A_s 比对各模型！
    def get_D_and_f(z):
        a = 1.0 / (1.0 + z)
        lna = math.log(a)
        d, dp = sol.sol(lna)
        return d / a_ini, dp / d

    return get_D_and_f

def make_standard_bg(H0, Om0, fde):
    """分支 P-I 及所有物质独立守恒模型 (rho_m ~ a^-3) 的背景回调"""
    h = H0 / 100.0
    Or0 = cosmo.OMEGA_RAD_H2 / h**2
    Ode0 = 1.0 - Om0 - Or0

    def E2_of_a(a):
        return Or0 * a**(-4) + Om0 * a**(-3) + Ode0 * fde(a, Om0, Ode0, Or0)

    def bg(a):
        E2 = E2_of_a(a)
        Om_a = (Om0 * a**(-3)) / E2
        # 中心差分求 d(ln E)/d(ln a) = 0.5 * d(ln E^2)/d(ln a)
        eps = 1e-5
        E2_p = E2_of_a(a * math.exp(eps))
        E2_m = E2_of_a(a * math.exp(-eps))
        dlnE = 0.25 * (math.log(E2_p) - math.log(E2_m)) / eps
        return E2, Om_a, dlnE

    return bg

# ============================================================
# 4. 分支 P-II（物质-暗能量直接耦合交换 IDE）背景求解 + DESI/Planck 独立拟合
# ============================================================
def solve_ide_background(gamma_ide, H0, Om0):
    """
    分支 P-II: 纯真空压强 p_DE = -rho_DE，能量在暗物质与真空张力之间直接交换：
      d(rho_m)/d(lna)  = -3*rho_m - 3*gamma_ide * (Om(a) - Ode(a)) * rho_DE
      d(rho_DE)/d(lna) =          + 3*gamma_ide * (Om(a) - Ode(a)) * rho_DE
    (单位化到今日临界密度 rho_crit0，即 y_m(1)=Om0, y_de(1)=Ode0)
    """
    h = H0 / 100.0
    Or0 = cosmo.OMEGA_RAD_H2 / h**2
    Ode0 = 1.0 - Om0 - Or0

    def rhs(lna, y):
        ym, yde = y
        if ym <= 0 or yde < 0:
            return [0.0, 0.0]
        a = math.exp(lna)
        yr = Or0 * a**(-4)
        tot = yr + ym + yde
        Q_dimless = 3.0 * gamma_ide * ((ym - yde) / tot) * yde
        return [-3.0 * ym - Q_dimless, +Q_dimless]

    sol = solve_ivp(rhs, [0.0, -10.5], [Om0, Ode0], method='RK45', dense_output=True, rtol=1e-8, atol=1e-13)
    if not sol.success:
        return None

    # 计算等效高红移有效 Om_early = lim_{a->0} ym(a) * a^3 (检验能量交换是否改变早期物质密度!)
    a_cmb = 1.0 / 1090.0
    ym_cmb, yde_cmb = sol.sol(math.log(a_cmb))
    Om_early_eff = ym_cmb * (a_cmb**3)

    def E_of_z(z):
        a = 1.0 / (1.0 + z)
        lna = math.log(max(a, 1e-12))
        if lna >= -10.5:
            ym, yde = sol.sol(lna)
        else:
            ym_e, yde_e = sol.sol(-10.5)
            ym = ym_e * math.exp(-3.0 * (lna + 10.5))
            yde = max(yde_e, 0.0) * math.exp(3.0 * gamma_ide * (lna + 10.5))
        val = Or0 * a**(-4) + ym + max(yde, 0.0)
        if val <= 0 or ym <= 0:
            return np.nan
        return math.sqrt(val)

    def bg_func(a):
        lna = math.log(a)
        ym, yde = sol.sol(lna)
        yr = Or0 * a**(-4)
        E2 = yr + ym + max(yde, 0.0)
        Om_a = ym / E2
        # 解析导数 d(E^2)/d(lna) = -4*yr - 3*ym (总能动张量严格守恒! Q 精确相消!)
        dlnE = 0.5 * (-4.0 * yr - 3.0 * ym) / E2
        return E2, Om_a, dlnE

    return sol, E_of_z, bg_func, Om_early_eff

def compute_ide_observables(H0, Om0, wb, gamma_ide):
    h = H0 / 100.0
    Or0 = cosmo.OMEGA_RAD_H2 / h**2
    Ode0 = 1.0 - Om0 - Or0
    if Ode0 <= 0.05 or Om0 <= 0.10 or H0 <= 45.0 or H0 >= 95.0 or wb <= 0.015:
        return None
    out = solve_ide_background(gamma_ide, H0, Om0)
    if out is None:
        return None
    sol, E_of_z, bg_func, Om_early_eff = out
    if Om_early_eff <= 0.05:
        return None
    # 早期复合/拖拽红移由早期真实物质密度 wm_early = Om_early_eff * h^2 决定!
    wm_early = Om_early_eff * h**2
    z_star = cosmo.z_star_calibrated(wb, wm_early)
    z_d = cosmo.z_drag_calibrated(wb, wm_early)
    R_coeff = 3.0 * wb / (4.0 * cosmo.OMEGA_GAMMA_H2)

    def rs_of_z(z_lim):
        a_lim = 1.0 / (1.0 + z_lim)
        def int_a(a):
            if a <= 1e-12:
                return 0.0
            Ez = E_of_z(1.0 / a - 1.0)
            cs = 1.0 / math.sqrt(3.0 * (1.0 + R_coeff * a))
            return cs / (a * a * Ez)
        val, _ = quad(int_a, 0.0, a_lim, epsrel=1e-7, limit=120)
        return (cosmo.C_KMS / H0) * val

    r_star = rs_of_z(z_star)
    r_d = rs_of_z(z_d)

    z_targets = sorted(set([b[1] for b in cosmo.DESI_DR2_BINS] + [z_star]))
    DM_map = {}
    z_prev, cum = 0.0, 0.0
    for zt in z_targets:
        seg, _ = quad(lambda z: 1.0 / E_of_z(z), z_prev, zt, epsrel=1e-7, limit=100)
        cum += seg
        DM_map[zt] = (cosmo.C_KMS / H0) * cum
        z_prev = zt

    DM_star = DM_map[z_star]
    l_A = math.pi * DM_star / r_star
    # 注意！Planck 移位参数 R = sqrt(Om_early_eff * H0^2) * D_M(z_*)/c 由早期物质密度决定！
    R_shift = math.sqrt(Om_early_eff) * (H0 / cosmo.C_KMS) * DM_star

    bin_preds = []
    for _, z, mode, _, _, _, _, _ in cosmo.DESI_DR2_BINS:
        dm = DM_map[z]
        dh = (cosmo.C_KMS / H0) / E_of_z(z)
        if mode == "DV":
            bin_preds.append(((z * dm**2 * dh)**(1.0 / 3.0) / r_d, None))
        else:
            bin_preds.append((dm / r_d, dh / r_d))

    return {
        "H0": H0, "Om": Om0, "Om_early": Om_early_eff, "wb": wb,
        "r_star": r_star, "r_d": r_d, "l_A": l_A, "R_shift": R_shift,
        "bin_preds": bin_preds, "bg_func": bg_func,
        "Ode_star": max(sol.sol(math.log(1.0/(1.0+z_star)))[1], 0.0) / (E_of_z(z_star)**2)
    }

def fit_ide_model():
    def loss(params):
        H0, Om0, wb, g = params
        obs = compute_ide_observables(H0, Om0, wb, g)
        if obs is None:
            return 1e12
        return cosmo.chi2_joint(obs)[0]

    res = minimize(loss, [68.0, 0.30, 0.02237, 0.25], method='Nelder-Mead', options={'maxiter': 1500})
    res = minimize(loss, res.x, method='Powell', bounds=[(55, 82), (0.15, 0.45), (0.0215, 0.0235), (-1.0, 2.0)])
    H0, Om0, wb, g = res.x
    obs = compute_ide_observables(H0, Om0, wb, g)
    tot, bao, cmb = cosmo.chi2_joint(obs)
    return {"H0": H0, "Om": Om0, "Om_early": obs["Om_early"], "wb": wb, "gamma": g,
            "chi2_tot": tot, "BIC": tot + 4 * math.log(16), "obs": obs}

# ============================================================
# 5. 主流程：锚定 Planck 2018 原初振幅 A_s，全线对比 5 大模型
# ============================================================
if __name__ == "__main__":
    print("=" * 106)
    print("【零作弊锚定】按 Planck 2018 基准点 (H0=67.36, Om=0.3153, wb=0.02237) 锁死原初扰动振幅 A_s")
    print("=" * 106)
    # 计算 Planck 2018 基准点的线性增长与转移函数，锚定 sigma8_Planck = 0.8111 (S8 = 0.8315)
    bg_planck = make_standard_bg(67.36, 0.3153, cosmo.fde_lcdm)
    Df_planck = solve_linear_growth(67.36, 0.3153, 0.02237, bg_planck)
    D0_planck, f0_planck = Df_planck(0.0)
    I8_planck = sigma8_transfer_integral(67.36, 0.3153, 0.02237)
    SIGMA8_PLANCK_FID = 0.8111
    NORM_AS = SIGMA8_PLANCK_FID / (D0_planck * I8_planck)
    print(f"  Planck 2018 基准: D(0)/a_ini = {D0_planck:.2f}, f(0) = {f0_planck:.4f}, σ8 = {SIGMA8_PLANCK_FID:.4f}, S8 = {SIGMA8_PLANCK_FID*math.sqrt(0.3153/0.3):.4f}")

    # 1. 先运行背景最佳拟合（复用暗礁②精准结果 + 新拟合分支 P-II）
    r_lcdm = cosmo.fit_model("0. 标准平直 ΛCDM", lambda ex, Om, Ode0, Or: cosmo.fde_lcdm, [], [], 0)
    r_p4   = cosmo.fit_model("1. 旧稿 P4 追踪子", lambda ex, Om, Ode0, Or: cosmo.fde_old_p4, [], [], 0)
    r_p1   = cosmo.fit_model("2. 路3开放泡·分支 P-I (基底弛豫)", lambda ex, Om, Ode0, Or: cosmo.build_open_bubble_interpolator(ex[0], Om, Ode0, Or), [0.3], [(-1.0, 4.0)], 1)
    r_p2   = fit_ide_model()
    r_cpl  = cosmo.fit_model("4. 标杆 DESI CPL (2参)", lambda ex, Om, Ode0, Or: cosmo.make_fde_cpl(ex[0], ex[1]), [-0.5, -1.5], [(-1.5, 0.2), (-3.5, 1.5)], 2)

    # 汇总评估函数
    models_eval = []

    def evaluate_growth(label, H0, Om0, Om_early, wb, bg_func, chi2_bg, extra_str):
        Df = solve_linear_growth(H0, Om0, wb, bg_func)
        I8 = sigma8_transfer_integral(H0, Om_early, wb)
        D0, f0 = Df(0.0)
        sig8_0 = NORM_AS * D0 * I8
        S8 = sig8_0 * math.sqrt(Om0 / 0.3)

        # 计算 6 个 SDSS/BOSS/eBOSS RSD 点的 f*sigma8(z) 与 chi2_RSD
        fs8_preds = []
        chi2_rsd = 0.0
        for _, z, val, err in RSD_DATA:
            Dz, fz = Df(z)
            fs8 = fz * (NORM_AS * Dz * I8)
            fs8_preds.append(fs8)
            chi2_rsd += ((fs8 - val) / err)**2

        # 计算高红移 z=1.0 相对 ΛCDM(Planck+DESI) 的偏移
        D1, f1 = Df(1.0)
        fs8_z1 = f1 * (NORM_AS * D1 * I8)

        models_eval.append({
            "label": label, "H0": H0, "Om0": Om0, "Om_early": Om_early,
            "sig8": sig8_0, "S8": S8, "f0": f0, "fs8_z1": fs8_z1,
            "chi2_bg": chi2_bg, "chi2_rsd": chi2_rsd, "chi2_all": chi2_bg + chi2_rsd,
            "Df": Df, "I8": I8, "fs8_preds": fs8_preds, "extra": extra_str
        })

    evaluate_growth("0. 标准 ΛCDM (DESI+CMB)", r_lcdm["H0"], r_lcdm["Om"], r_lcdm["Om"], r_lcdm["wb"],
                    make_standard_bg(r_lcdm["H0"], r_lcdm["Om"], r_lcdm["fde"]), r_lcdm["chi2_tot"], "0 新参")
    evaluate_growth("1. 旧稿 P4 追踪子", r_p4["H0"], r_p4["Om"], r_p4["Om"], r_p4["wb"],
                    make_standard_bg(r_p4["H0"], r_p4["Om"], r_p4["fde"]), r_p4["chi2_tot"], "w0=-0.909")
    evaluate_growth("2. 路3开放泡·分支 P-I", r_p1["H0"], r_p1["Om"], r_p1["Om"], r_p1["wb"],
                    make_standard_bg(r_p1["H0"], r_p1["Om"], r_p1["fde"]), r_p1["chi2_tot"], f"γ={r_p1['extra'][0]:.3f}")
    evaluate_growth("3. 路3开放泡·分支 P-II (IDE)", r_p2["H0"], r_p2["Om"], r_p2["Om_early"], r_p2["wb"],
                    r_p2["obs"]["bg_func"], r_p2["chi2_tot"], f"γ_IDE={r_p2['gamma']:.3f}")
    evaluate_growth("4. 标杆 DESI CPL (2参)", r_cpl["H0"], r_cpl["Om"], r_cpl["Om"], r_cpl["wb"],
                    make_standard_bg(r_cpl["H0"], r_cpl["Om"], r_cpl["fde"]), r_cpl["chi2_tot"], f"w0={r_cpl['extra'][0]:.2f},wa={r_cpl['extra'][1]:.2f}")

    print("\n" + "=" * 116)
    print("【全线微扰总战报】Planck 2018 CMB + DESI DR2 BAO (背景 16 点) + BOSS/eBOSS RSD fσ8 (微扰 6 点)")
    print("=" * 116)
    print(f"{'模型名称':<26s} | {'H0':>5s} | {'Ωm0':>6s} | {'σ8':>6s} | {'S8':>6s} | {'χ²_BG':>6s} | {'χ²_RSD':>6s} | {'χ²_ALL':>6s} | {'Δχ²_ALL':>7s} | {'参数'}")
    print("-" * 116)
    base_all = models_eval[0]["chi2_all"]
    base_fs8_z1 = models_eval[0]["fs8_z1"]
    for m in models_eval:
        print(f"{m['label']:<26s} | {m['H0']:5.2f} | {m['Om0']:6.4f} | {m['sig8']:6.4f} | {m['S8']:6.4f} | {m['chi2_bg']:6.2f} | {m['chi2_rsd']:6.2f} | {m['chi2_all']:6.2f} | {m['chi2_all']-base_all:+7.2f} | {m['extra']}")
    print("-" * 116)

    print("\n>>> 关键对比解读（对比 2024-2025 最新实测 σ8 与 S8）：")
    print("    实测坐标: Planck CMB S8 = 0.832±0.013 | DESI DR1 FS+CMB σ8 = 0.812±0.005, S8 ≈ 0.820±0.009")
    print("              KiDS-Legacy 2025 S8 = 0.815±0.019 | DES Y3 S8 = 0.772±0.017 | HSC Y3 S8 = 0.776±0.033")
    for m in models_eval:
        dev_z1 = (m["fs8_z1"] / base_fs8_z1 - 1.0) * 100.0
        t_kids = (m["S8"] - 0.815) / 0.0185
        t_des  = (m["S8"] - 0.772) / 0.017
        t_desi_s8 = (m["sig8"] - 0.8121) / 0.0053
        print(f"    - {m['label']:<24s}: z=1 fσ8 相对ΛCDM {dev_z1:+5.2f}% | 距DESI σ8: {t_desi_s8:+5.2f}σ | 距KiDS-2025: {t_kids:+5.2f}σ | 距DES-Y3: {t_des:+5.2f}σ")

    print(f"\n>>> 分支 P-II (物质-暗能量直接耦合 IDE) 额外核查：")
    print(f"    今日 Ω_m(0) = {r_p2['Om']:.4f}, 早期等效 Ω_m(early) = {r_p2['Om_early']:.4f} (偏差 {(r_p2['Om']/r_p2['Om_early']-1)*100:+.2f}%)")
    print(f"    CMB 处早期暗能量占比 Ω_DE(z*=1090) = {r_p2['obs']['Ode_star']:.2e}")

    # ============================================================
    # 6. 绘制 f*sigma8(z) 演化曲线 & S8 实测对比双图
    # ============================================================
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        plt.rcParams['font.sans-serif'] = ['Microsoft YaHei', 'DejaVu Sans']
        plt.rcParams['axes.unicode_minus'] = True
        plt.rcParams['mathtext.fontset'] = 'dejavusans'

        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.6), dpi=160)

        # 左图: f*sigma8(z) vs 红移 z
        z_arr = np.linspace(0.0, 1.8, 200)
        styles = [
            ('#495057', '--', 1.8),  # LCDM
            ('#e03131', ':',  2.0),  # Old P4
            ('#099268', '-',  2.8),  # Branch P-I
            ('#f08c00', '-.', 2.4),  # Branch P-II (IDE)
            ('#1971c2', '--', 1.8),  # DESI CPL
        ]
        for m, (col, ls, lw) in zip(models_eval, styles):
            fs8_curve = [m["Df"](z)[1] * (NORM_AS * m["Df"](z)[0] * m["I8"]) for z in z_arr]
            ax1.plot(z_arr, fs8_curve, color=col, linestyle=ls, linewidth=lw,
                     label=f"{m['label']} (χ²_RSD={m['chi2_rsd']:.2f})")

        z_obs = [d[1] for d in RSD_DATA]
        v_obs = [d[2] for d in RSD_DATA]
        e_obs = [d[3] for d in RSD_DATA]
        ax1.errorbar(z_obs, v_obs, yerr=e_obs, fmt='ko', capsize=4, markersize=6, label="SDSS/BOSS/eBOSS DR16 实测 $f\\sigma_8$")
        ax1.set_xlim(0.0, 1.75)
        ax1.set_ylim(0.20, 0.72)
        ax1.set_xlabel("红移  $z$", fontsize=11.5)
        ax1.set_ylabel("线性结构增长率  $f\\sigma_8(z)$", fontsize=11.5)
        ax1.set_title("线性微扰增长率 $f\\sigma_8(z)$ 实测对比（锚定 Planck $A_s$）", fontsize=12, fontweight='bold')
        ax1.legend(loc='lower left', fontsize=8.0, framealpha=0.92)
        ax1.grid(True, linestyle=':', alpha=0.45)

        # 右图: S8 综合横向打靶图 (模型预言 vs 5 大实测实验)
        y_pos = np.arange(len(models_eval))
        s8_vals = [m["S8"] for m in models_eval]
        cols_bar = ['#495057', '#e03131', '#099268', '#f08c00', '#1971c2']

        # 背景实验带
        ax2.axvspan(0.832 - 0.013, 0.832 + 0.013, color='#868e96', alpha=0.22, label="Planck 2018 CMB (0.832±0.013)")
        ax2.axvspan(0.815 - 0.021, 0.815 + 0.016, color='#20c997', alpha=0.20, label="KiDS-Legacy 2025 (0.815±0.019)")
        ax2.axvspan(0.772 - 0.017, 0.772 + 0.017, color='#339af0', alpha=0.20, label="DES Y3 弱透镜 (0.772±0.017)")

        ax2.scatter(s8_vals, y_pos, c=cols_bar, s=110, zorder=5, edgecolors='black', linewidth=0.8)
        for i, m in enumerate(models_eval):
            ax2.text(m["S8"] + 0.004, i, f"S8={m['S8']:.3f} (σ8={m['sig8']:.3f})", va='center', fontsize=8.8, fontweight='bold', color=cols_bar[i])

        ax2.set_yticks(y_pos)
        ax2.set_yticklabels([m["label"] for m in models_eval], fontsize=9.2)
        ax2.set_xlim(0.73, 0.925)
        ax2.set_xlabel(r"聚类振幅  $S_8 = \sigma_8 \sqrt{\Omega_m / 0.3}$", fontsize=11.5)
        ax2.set_title("各模型 $S_8$ 预言 vs 2025 最新弱透镜 & CMB 实测带", fontsize=12, fontweight='bold')
        ax2.legend(loc='upper left', fontsize=7.8, framealpha=0.92)
        ax2.grid(True, axis='x', linestyle=':', alpha=0.45)

        plt.tight_layout()
        plt.savefig("fsigma8_s8_check.png", dpi=160)
        print("\n[图表已生成] fsigma8_s8_check.png")
    except Exception as e:
        print(f"\n[绘图跳过] {e}")
