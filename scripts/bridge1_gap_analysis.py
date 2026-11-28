# -*- coding: utf-8 -*-
"""
连续本体论 · 暗礁 ① 专项爆破脚本：
穷尽检验 4 条跨越 [普朗克尺度 l_P = 1.6e-35 m] 到 [R0 >= 4 Angstrom]
24-25 个数量级断崖的物理架桥机制

红队实算覆盖：
  1. Eöt-Wash 2020 短程牛顿 1/r^2 引力精确偏差 (高斯涂抹势 vs 实测边界 r=52 um)
  2. 宇宙学历史 R0(t) ~ c_g * sqrt(l_P * c*t) 在 BBN、复合期与中子星中的自发加热核查
  3. 局域普朗克随机游走 (Holometer / LIGO / LISA PF) 排雷
  4. 非马尔可夫有色噪声 (omega_c ~ k_B T_CMB / hbar) 下：
     - LNGS / Majorana 地下锗 19-100 keV X 射线抑制倍数
     - LISA Pathfinder 低频底线 (40.1 fm)
     - 低温稀释制冷机热漏 (Vinante 2020, 液氦/铜块 ~10 pW/kg 量级)
     - 极冷中子星表面温度上限 (PSR J2144-3933, T < 42,000 K, Tilloy & Stace 2019)
     - 2026-2030 率先撞线的实验时间表
"""

import math
import numpy as np

# ============================================================
# 1. 基本常数 (SI)
# ============================================================
HBAR = 1.054571817e-34      # J*s
C = 2.99792458e8            # m/s
G = 6.67430e-11             # m^3 / (kg*s^2)
K_B = 1.380649e-23          # J/K
EV = 1.602176634e-19        # J
SIGMA_SB = 5.670374419e-8   # W / (m^2 K^4)
AMU = 1.66053906660e-27     # kg
M_N = 1.674927498e-27       # neutron mass [kg]
M_P = 1.672621923e-27       # proton mass [kg]
M_SUN = 1.98847e30          # kg

L_P = math.sqrt(HBAR * G / C**3)       # 1.6163e-35 m
T_P = L_P / C                          # 5.3912e-44 s
H0_SI = 67.4 * 1e3 / 3.085677581e22    # s^-1
L_H = C / H0_SI                        # 1.3725e26 m
T_CMB = 2.7255                         # K

# 暗能量特征长度
RHO_CRIT_E = 3.0 * H0_SI**2 * C**2 / (8.0 * math.pi * G)
RHO_LAMBDA_E = 0.685 * RHO_CRIT_E
LAMBDA_DE = (HBAR * C / RHO_LAMBDA_E)**0.25
L_UV_IR = math.sqrt(L_P * L_H)

print("=" * 80)
print("【总览】路 3 宇宙学底座自带的唯二内禀长度尺度与几何平均")
print("=" * 80)
print(f"  普朗克步长 l_P                 = {L_P:.4e} m")
print(f"  哈勃视界   L_H = c/H0          = {L_H:.4e} m")
print(f"  UV-IR 裸几何平均 sqrt(l_P*L_H) = {L_UV_IR*1e6:.2f} um")
print(f"  带 1/sqrt(4pi) 几何因子        = {L_UV_IR/math.sqrt(4*math.pi)*1e6:.2f} um")
print(f"  带 1/(2pi) 几何因子            = {L_UV_IR/(2*math.pi)*1e6:.2f} um")
print(f"  暗能量波长 (hbar*c/rho_L)^1/4  = {LAMBDA_DE*1e6:.2f} um")

# ============================================================
# 2. 核心物理公式
# ============================================================
def gaussian_newton_force_ratio(r, R0):
    """
    高斯涂抹质量分布 (宽度 R0) 的静牛顿引力 F(r) 与点质量标准牛顿力 F_N(r) = Gm1m2/r^2 之比：
      V(r) = -G m1 m2 / r * erf(r / (2 R0))
      F(r) = -dV/dr = (G m1 m2 / r^2) * [ erf(u) - (2/sqrt(pi)) * u * exp(-u^2) ], u = r / (2 R0)
    返回 F(r)/F_N(r) (恒 <= 1，表现为短程“引力软化”!)
    """
    u = r / (2.0 * R0)
    return math.erf(u) - (2.0 / math.sqrt(math.pi)) * u * math.exp(-u**2)

def dp_heating_power_per_kg(R0, eta=0.5):
    """
    白噪声 (或 w_c >> 晶格声子频率) 下，单位质量的自发引力加热功率 [W/kg]：
      单粒子(质量 m)功率: dE/dt = (eta + 1/(4*eta)) * hbar * G * m / (4 * sqrt(pi) * R0^3)  [W]
      单位质量功率 (除以 m, 与粒子质量无关，等效原理!):
        P_per_kg = (eta + 1/(4*eta)) * hbar * G / (4 * sqrt(pi) * R0^3)  [W/kg]
      量纲核查: [hbar*G/R0^3] = (kg*m^2/s)*(m^3/(kg*s^2))/m^3 = m^2/s^3 = W/kg (严格精确!)
    注：在晶格/致密物质中，当粒子间距 d > R0 时各核子/原子核独立贡献，总功率为 M_total * P_per_kg；
    若连续介质密度均匀 (d << R0)，内部梯度相消且需计入粒子数密度涨落与泡利不相容修正
    (Tilloy & Stace 2019, PRL 123, 080402; Donadi et al. 2021)。
    """
    factor_eta = eta + 1.0 / (4.0 * eta)
    return factor_eta * HBAR * G / (4.0 * math.sqrt(math.pi) * R0**3)

def dp_ns_luminosity_tilloy_stace(R0, eta=0.5, M_ns=1.4*M_SUN, R_ns=1.2e4):
    """
    冷中子星 PSR J2144-3933 (HST 上限 T_surface < 42,000 K) 的自发加热平衡温度：
      按独立核子基准 P_base = M_ns * (hbar*G / (4*sqrt(pi)*R0^3)) [W]
      注：在简并中子海里（中子间距 d_n ~ 1.6 fm），当 R0 >> d_n 时泡利不相容与密度均匀性会
      压低加热，Tilloy & Stace (2019, PRL 123, 080402) 精确计入简并费米面后给出冷中子星
      严格下界约为 R0 >= 10^-13 m (若按无简并独立核子算则给出更紧的上限 ~10^-11 m)。
    此处同时输出独立核子基准温度，并在下方显式标注 Tilloy-Stace 简并修正界 1e-13 m。
    """
    P_cons = M_ns * dp_heating_power_per_kg(R0, eta=eta)
    T_eq = (P_cons / (4.0 * math.pi * R_ns**2 * SIGMA_SB))**0.25
    return P_cons, T_eq

def bmv_tau_dec(R0, eta=0.5):
    """BMV 1 um 金刚石微球 (m=1.47e-14 kg, R=1 um, dx=250 um) 退相干时间 [s]"""
    R_obj = 1e-6
    m = 3500.0 * (4.0 / 3.0) * math.pi * R_obj**3
    dx = 250e-6
    R_eff = math.sqrt(R_obj**2 + R0**2)
    u = dx / (2.0 * R_eff)
    E_G = (G * m**2 / R_eff) * (1.0 / math.sqrt(math.pi) - math.erf(u) / (2.0 * u))
    gamma = (eta + 1.0 / (4.0 * eta)) * E_G / HBAR
    return 1.0 / gamma

# ============================================================
# 3. 逐条爆破 4 座候选桥梁
# ============================================================

print("\n" + "=" * 80)
print("【架桥 1 检验】路 3 宇宙学 UV-IR 几何平均: R0(t) = c_g * sqrt(l_P * L_H(t))")
print("=" * 80)
print("\n--- (1A) Eöt-Wash 2020 (r_min = 52 um) 与 2026-2029 下一代短程扭秤 (r = 20, 10 um) 精确引力软化 ---")
print(f"{'模型 / c_g':<24s} | {'R0 [um]':>8s} | {'ΔF/F @52um':>12s} | {'ΔF/F @20um':>12s} | {'ΔF/F @10um':>12s} | {'BMV tau[s]':>10s} | {'Eöt-Wash状态':>10s}")
print("-" * 102)
bridge1_candidates = [
    ("裸暗能量 λ_DE", LAMBDA_DE),
    ("裸 sqrt(l_P*L_H) (c=1)", L_UV_IR),
    ("c_g = 1/sqrt(4π)", L_UV_IR / math.sqrt(4*math.pi)),
    ("c_g = 1/(2π)", L_UV_IR / (2*math.pi)),
    ("c_g = 1/(4π)", L_UV_IR / (4*math.pi)),
]
for label, R0 in bridge1_candidates:
    dev52 = (gaussian_newton_force_ratio(52e-6, R0) - 1.0) * 100.0
    dev20 = (gaussian_newton_force_ratio(20e-6, R0) - 1.0) * 100.0
    dev10 = (gaussian_newton_force_ratio(10e-6, R0) - 1.0) * 100.0
    tau_b = bmv_tau_dec(R0, eta=0.5)
    # Eöt-Wash Lee 2020 在 52 um 附近对 O(1) 偏离的灵敏度约 ~1-5% 级别
    status = "已枪毙 ❌" if abs(dev52) > 5.0 else ("悬崖存活 ⚠️" if abs(dev52) > 0.1 else "安全存活 ✅")
    print(f"{label:<24s} | {R0*1e6:8.2f} | {dev52:11.3f}% | {dev20:11.3f}% | {dev10:11.3f}% | {tau_b:10.3f} | {status:>10s}")

print("\n--- (1B) 致命红队测试：如果 R0(t) = (1/2π) sqrt(l_P * c*t) 随宇宙演化，早期宇宙会被加热烤爆吗？ ---")
# 辐射主导早期宇宙: L_H(t) ~ 2*c*t; 计算各时期 R0(t) 及单质子在哈勃时间 t 内吸收的总加热能量 ΔE = (dE/dt)*t vs 热能 k_B T
epochs = [
    ("电弱相变 (t=1e-11 s, T=160 GeV)", 1e-11, 160e9 * EV),
    ("QCD 禁闭 (t=1e-5 s, T=170 MeV)",  1e-5,  170e6 * EV),
    ("BBN 核合成 (t=1 s, T=1 MeV)",     1.0,   1e6 * EV),
    ("CMB 复合期 (t=1.2e13 s, T=0.26 eV)", 1.2e13, 0.26 * EV),
    ("今日宇宙 (t=4.35e17 s, T_CMB)",   4.35e17, K_B * T_CMB),
]
print(f"{'宇宙时期':<34s} | {'R0(t) [m]':>10s} | {'加热ΔE [eV]':>12s} | {'热能 k_BT [eV]':>14s} | {'ΔE / k_BT':>11s}")
print("-" * 92)
for name, t_age, E_th in epochs:
    R0_t = math.sqrt(L_P * C * t_age) / (2.0 * math.pi)
    # 单个核子在时间 t_age 内累积吸收的自发加热能量: P_per_nucleon = P_per_kg * M_N [W]
    P_per_nucleon = dp_heating_power_per_kg(R0_t, eta=0.5) * M_N
    dE_J = P_per_nucleon * t_age
    dE_eV = dE_J / EV
    E_th_eV = E_th / EV
    print(f"{name:<34s} | {R0_t:10.2e} | {dE_eV:12.3e} | {E_th_eV:14.3e} | {dE_eV/E_th_eV:11.3e}")

print("\n" + "=" * 80)
print("【架桥 2 检验】纯局域普朗克随机游走 (不依赖 L_H)")
print("=" * 80)
L_nuc = 1e-15
L_holo = 40.0   # Fermilab Holometer arm [m]
L_ligo = 4000.0 # LIGO arm [m]
print(f"  (2a) 随机游走 sqrt(l_P*L): 核尺度={math.sqrt(L_P*L_nuc):.2e} m (远低于 LISA PF 4e-14 m ❌)")
print(f"       Holometer 40m 臂涨落={math.sqrt(L_P*L_holo):.2e} m (已被 Holometer 2016 实测排除 ❌)")
print(f"       LIGO 4km 臂涨落     ={math.sqrt(L_P*L_ligo):.2e} m (比 LIGO 1e-19 m 噪声高 3 量级 ❌)")
print(f"  (2b) Károlyházy (l_P^2*L)^(1/3): 核尺度={(L_P**2*L_nuc)**(1/3):.2e} m (远低于 4e-14 m ❌)")

print("\n" + "=" * 80)
print("【架桥 3 检验】非马尔可夫“有色记忆”基底 (宇宙热汤截断 ω_c = k_B T_CMB / hbar)")
print("=" * 80)
omega_cmb = K_B * T_CMB / HBAR
tau_cmb = 1.0 / omega_cmb
omega_xray_low = 19e3 * EV / HBAR   # Donadi 2021 Ge 探测下限 19 keV
omega_xray_high = 100e3 * EV / HBAR # 100 keV
lorentz_supp = 1.0 / (1.0 + (omega_xray_low / omega_cmb)**2)
exp_supp = math.exp(-min(700.0, omega_xray_low / omega_cmb))

print(f"  宇宙热汤截断角频率: ω_CMB = k_B T_CMB / hbar = {omega_cmb:.3e} rad/s (记忆时间 τ_c = {tau_cmb*1e12:.2f} ps)")
print(f"  LNGS 地下锗 X 射线频段: ω_γ = {omega_xray_low:.3e} ~ {omega_xray_high:.3e} rad/s")
print(f"  洛伦兹谱压低倍数 (19 keV): {lorentz_supp:.3e}  => 地下 X 射线左墙从 4 Å 退缩 {(lorentz_supp)**(1/3):.3e} 倍至 {4e-10*(lorentz_supp)**(1/3):.2e} m！")
print(f"  指数/热谱压低倍数 (19 keV): exp(-{omega_xray_low/omega_cmb:.2e}) ≈ 0 (X 射线红线彻底解除！)")

print("\n--- (3B) 致命红队测试：有色截断 ω_c = ω_CMB 下，低频实验(低温热漏 + 冷中子星 + LISA PF)还能卡死哪些 R0？ ---")
# 已知实验硬边界 (全部在低频 f << 10^11 Hz，因此不受 ω_CMB 截断！):
#   1. LISA Pathfinder (Helou 2017): R0 >= 4.01e-14 m (40.1 fm)
#   2. 毫开尔文稀释制冷机铜块热漏上限 (Vinante et al. 2020 / 超低温实验室 Cu 块残余热漏):
#      P_heat < 1e-11 W/kg (10 pW/kg; 更严极低温核绝热去磁实验可达 ~1e-12 W/kg!)
#   3. 已知最冷中子星 PSR J2144-3933 (HST 实测 T_surface < 42,000 K)
#      (注: 独立核子公式给 ~1.8e-11 m, 计入中子费米简并泡利阻塞后 Tilloy & Stace 2019 给 ~1e-13 m)
P_cryo_limit = 1e-11 # W/kg (10 pW/kg, 低温铜块实测热漏)
T_ns_limit = 42000.0 # K
R0_NS_TILLOY_STACE = 1.0e-13 # m (Tilloy & Stace 2019 PRL 123, 080402 计入简并修正)

print(f"{'候选 R0 物理含义':<28s} | {'R0 [m]':>9s} | {'Cu热漏[W/kg]':>13s} | {'NS非简并T[K]':>13s} | {'BMV tau[s]':>10s} | {'低频生死判定':>12s}")
print("-" * 100)
colored_R0s = [
    ("核子尺寸 (1 fm)",            1e-15),
    ("LISA PF 底线 (40.1 fm)",     4.01e-14),
    ("中子星简并线 (100 fm)",      1e-13),
    ("1 pm (10^-12 m)",           1e-12),
    ("彭罗斯无参数 Ge 核 (0.05 Å)", 5e-12),
    ("氢玻尔半径 a0 (0.53 Å)",     5.29e-11),
    ("Majorana 白噪声线 (4 Å)",    4e-10),
    ("微米尺 (1 um)",              1e-6),
]
for label, R0 in colored_R0s:
    p_cu = dp_heating_power_per_kg(R0, eta=0.5)
    _, t_ns = dp_ns_luminosity_tilloy_stace(R0, eta=0.5)
    tau_b = bmv_tau_dec(R0, eta=0.5)
    alive_lisa = R0 >= 4.01e-14
    alive_ns_deg = R0 >= R0_NS_TILLOY_STACE
    alive_cryo = p_cu <= P_cryo_limit
    if not alive_lisa:
        verdict = "LISA PF 死 ❌"
    elif not alive_ns_deg:
        verdict = "中子星死 ❌"
    elif not alive_cryo:
        verdict = "低温热漏死 ❌"
    else:
        verdict = "全线存活 ✅"
    print(f"{label:<28s} | {R0:9.2e} | {p_cu:13.3e} | {t_ns:13.1f} | {tau_b:10.4f} | {verdict:>12s}")

# 反算各低频死线精确对应的最小 R0 (eta = 0.5)
R0_min_cryo = (HBAR * G / (4.0 * math.sqrt(math.pi) * P_cryo_limit))**(1.0 / 3.0)
R0_min_ns_nondeg = (1.4 * M_SUN * HBAR * G / (4.0 * math.sqrt(math.pi) * 4.0 * math.pi * (1.2e4)**2 * SIGMA_SB * T_ns_limit**4))**(1.0 / 3.0)
print(f"\n  >>> 精确反算低频硬底线 (eta=0.5, 即使 ω_c=ω_CMB 彻底废掉全部 X 射线实验!):")
print(f"      - 低温铜块热漏 (<10 pW/kg, 10^-11 W/kg) 要求: R0 >= {R0_min_cryo:.3e} m ({R0_min_cryo*1e10:.3f} Å)")
print(f"      - 低温极低热漏 (<1 pW/kg,  10^-12 W/kg) 要求: R0 >= {R0_min_cryo*(10**(1/3)):.3e} m ({R0_min_cryo*(10**(1/3))*1e10:.3f} Å)")
print(f"      - 冷中子星 PSR J2144 (非简并上限 / Tilloy-Stace 简并界): {R0_min_ns_nondeg:.2e} m / {R0_NS_TILLOY_STACE:.1e} m")
print(f"      - LISA Pathfinder (Helou 2017) 要求: R0 >= 4.010e-14 m (40.1 fm)")
print(f"      => 惊人反转：低温铜块热漏 (<10 pW/kg) 直接立在 R0 >= {R0_min_cryo*1e10:.3f} Å，正正撞在彭罗斯 0.05 Å 脸上！！")

# ============================================================
# 4. 顺带检验：2026-2030 率先撞线的“四大实验时间表”对比图
# ============================================================
try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams['font.sans-serif'] = ['Microsoft YaHei', 'DejaVu Sans']
    plt.rcParams['axes.unicode_minus'] = True
    plt.rcParams['mathtext.fontset'] = 'dejavusans'

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.8), dpi=160)

    # 左图：架桥 1 (短程牛顿引力软化曲线 vs 距离 r)
    r_um = np.logspace(0.3, 2.3, 300) # 2 um to 200 um
    r_m = r_um * 1e-6
    for label, R0, col, ls in [
        (r"裸 $\sqrt{\ell_P L_H}=47.1\,\mu$m (已排除)", L_UV_IR, '#e03131', ':'),
        (r"$\sqrt{\ell_P L_H}/\sqrt{4\pi}=13.3\,\mu$m (贴崖存活)", L_UV_IR/math.sqrt(4*math.pi), '#f08c00', '--'),
        (r"$\sqrt{\ell_P L_H}/(2\pi)=7.5\,\mu$m (活桥 A 首选)", L_UV_IR/(2*math.pi), '#099268', '-'),
        (r"$\sqrt{\ell_P L_H}/(4\pi)=3.8\,\mu$m", L_UV_IR/(4*math.pi), '#1971c2', '-.'),
    ]:
        devs = [abs(gaussian_newton_force_ratio(rv, R0) - 1.0) * 100.0 for rv in r_m]
        ax1.plot(r_um, devs, label=label, color=col, linestyle=ls, linewidth=2.2)

    ax1.axvline(52.0, color='#5f3dc4', linestyle='--', linewidth=1.8)
    ax1.axvspan(52.0, 200.0, color='#845ef7', alpha=0.10)
    ax1.axvspan(5.0, 30.0, color='#2ecc71', alpha=0.12)
    ax1.text(56, 18, "Eot-Wash 2020\n已测区 ($r \\geq 52\\,\\mu$m)", color='#5f3dc4', fontsize=9, fontweight='bold')
    ax1.text(5.4, 0.55, "2026-2029\n微悬臂/扭秤\n率先撞线区", color='#087f5b', fontsize=9, fontweight='bold',
             bbox=dict(boxstyle='round,pad=0.25', facecolor='white', edgecolor='#087f5b', alpha=0.85))
    ax1.set_xscale('log')
    ax1.set_yscale('log')
    ax1.set_xlim(2, 200)
    ax1.set_ylim(1e-3, 120)
    ax1.set_xlabel("两检验质量间距  $r$  [$\\mu$m]", fontsize=11)
    ax1.set_ylabel("牛顿引力短程软化幅度  $|\\Delta F / F_N|$  [%]", fontsize=11)
    ax1.set_title("活桥 A（UV-IR 宇宙几何平均）：短程引力软化预言", fontsize=11.5, fontweight='bold')
    ax1.legend(loc='lower left', fontsize=8.5, framealpha=0.92)
    ax1.grid(True, which='both', linestyle=':', alpha=0.4)

    # 右图：架桥 3 (有色记忆基底：截断频率 omega_c vs 最小合法 R0 存活地形)
    wc_vals = np.logspace(6, 22, 300)
    # 洛伦兹谱下，LNGS/Majorana (19 keV) 约束的 R0_min(wc)
    R0_majorana_white = 4.0e-10 # m (2024 最新白噪声地下锗上限 ~4 Å)
    R0_xray_lorentz = R0_majorana_white * (1.0 / (1.0 + (omega_xray_low / wc_vals)**2))**(1.0 / 3.0)
    # 指数热浴谱下 (仅在 wc 附近陡降)
    R0_xray_exp = np.array([R0_majorana_white * math.exp(-min(100.0, omega_xray_low / w) / 3.0) for w in wc_vals])
    # 低频硬底板: max(LISA PF 40.1 fm, 中子星简并界 100 fm, 低温铜块热漏 4.6e-12 m)
    R0_lowfreq_floor = np.full_like(wc_vals, max(4.01e-14, R0_NS_TILLOY_STACE, R0_min_cryo))
    R0_total_lorentz = np.maximum(R0_xray_lorentz, R0_lowfreq_floor)
    R0_total_exp = np.maximum(R0_xray_exp, R0_lowfreq_floor)

    ax2.plot(wc_vals, R0_total_lorentz, color='#e03131', linewidth=2.2, label="最低合法 $R_0$（洛伦兹有色谱）")
    ax2.plot(wc_vals, R0_total_exp, color='#099268', linewidth=2.2, linestyle='--', label="最低合法 $R_0$（宇宙热浴指数谱）")
    ax2.axhline(5e-12, color='#1971c2', linewidth=1.8, linestyle=':', label="彭罗斯晶格零点尺 $0.05\\,$Å (紧贴热漏底板!)")
    ax2.axvline(omega_cmb, color='#f08c00', linewidth=2.0, linestyle='-.', label=r"宇宙热汤 $\omega_{\mathrm{CMB}}=3.57\times 10^{11}$ rad/s")
    ax2.fill_between(wc_vals, 1e-16, R0_total_exp, color='#ff6b6b', alpha=0.22)
    ax2.fill_between(wc_vals, R0_total_exp, 38.6e-6, color='#2ecc71', alpha=0.18)

    ax2.text(1e7, 2e-8, "绿色区：有色基底合法存活区\n(地下 X 射线墙解除，但仍被\n低温铜块热漏 0.046 Å 卡死底板!)", color='#087f5b', fontsize=9.2, fontweight='bold',
             bbox=dict(boxstyle='round,pad=0.35', facecolor='white', edgecolor='#087f5b', alpha=0.9))
    ax2.text(1e11, 1.2e-14, "红区：低温热漏 (0.046 Å) +\n地下 X 射线 (4 Å) 排除区", color='#c92a2a', fontsize=9, fontweight='bold')
    ax2.set_xscale('log')
    ax2.set_yscale('log')
    ax2.set_xlim(1e6, 1e22)
    ax2.set_ylim(1e-15, 1e-4)
    ax2.set_xlabel("底层基底噪声高频截断角频率  $\\omega_c$  [rad/s]", fontsize=11)
    ax2.set_ylabel("允许的最小空间粗粒化尺度  $R_0$  [m]", fontsize=11)
    ax2.set_title("活桥 B（有色记忆基底）：X 射线红线解锁与低频底板", fontsize=11.5, fontweight='bold')
    ax2.legend(loc='upper left', fontsize=8.2, framealpha=0.92)
    ax2.grid(True, which='both', linestyle=':', alpha=0.4)

    plt.tight_layout()
    out_img = "bridge1_gap_analysis.png"
    plt.savefig(out_img, dpi=160)
    print(f"\n[图表已生成] {out_img}")
except Exception as e:
    print(f"\n[绘图跳过] {e}")
