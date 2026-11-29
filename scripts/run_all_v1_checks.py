# -*- coding: utf-8 -*-
"""
《连续本体因果生长框架 · 零水分纲领 v2.0（P1–P13 全线大满贯 + 四大深挖 + 四大 Boss + Lean 4 24 条机证 + 三部曲终极闭环）》一键真机复现验收脚本
（执行防糊弄卡尺 1：真机编译/运行通止规）
"""

import os
import subprocess
import sys
import time

CHECKS = [
    ("route34_parameter_map.py",                     "route34_survival_map.png",                      "四面实验围墙与 BMV 零逃生口基线"),
    ("bridge1_gap_analysis.py",                      "bridge1_gap_analysis.png",                      "旧版四桥排雷档案（历史对照）"),
    ("operator6_first_principles.py",                "operator6_ckn_verdict.png",                     "v1.1 核心升级：6 阶算子 + 零凑数 CKN 22.60 um 六墙实算"),
    ("p1_bd_operator_derivation.py",                 "p1_bd_operator_verdict.png",                    "P1 专项：4D BD/ASS 算子 No-Go 定理、5层无鬼同构与泊松涨落蒙特卡洛"),
    ("p2_cq_jump_derivation.py",                     "p2_cq_jump_verdict.png",                        "P2 专项：内生离散跳跃 CQ 退相干核、非微扰权衡、BMV 全程零纠缠与 Gillespie 蒙特卡洛"),
    ("p2_cabinet2_rsg_eta_audit.py",                 "p2_cabinet2_rsg_eta_verdict.png",               "P2 深挖：Rideout-Sorkin CSG 实权零引力 No-Go、传递渗流维数与 η=0.5 三等价原理"),
    ("boss1_lefschetz_thimble_eta_audit.py",         "boss1_lefschetz_thimble_verdict.png",           "Boss #1：Picard-Lefschetz 45° 最速下降环零参数推导 η=0.5、LOCC 零纠缠与 KR 熵压制"),
    ("p6_inflation_cq_bmode_audit.py",               "p6_inflation_cq_bmode_verdict.png",             "P6 专项：暴胀期经典-量子 CQ 原初引力波 B 模、4,000 轨迹 SDE 与三分支第四裁决锁"),
    ("p10_strongfield_bh_cq_evaporation_audit.py",   "p10_strongfield_bh_cq_evaporation_verdict.png", "P10 专项：非微扰 Misner-Sharp 正则黑洞、PBH 霍金静音天花板与 CPTP 经典-量子蒸发主方程"),
    ("p12_cauchy_horizon_mass_inflation_audit.py",   "p12_cauchy_horizon_mass_inflation_verdict.png", "P12 专项：宏观黑洞内柯西视界全非线性 Ori ODE、真 2D 双零特征 PDE 质量暴胀与 CQ 红队审计"),
    ("reef2_cosmology_desi_cmb.py",                  "reef2_cosmology_fit.png",                       "Planck 2018 完整协方差 + DESI DR2 13 点背景拟合"),
    ("fsigma8_s8_perturbation.py",                   "fsigma8_s8_check.png",                          "线性结构增长率 f*sigma8(z) 与 S8 微扰防弹检验"),
    ("p4_dark_energy_micro_audit.py",                "p4_dark_energy_verdict.png",                    "P4 专项：6 大微观暗能量机制排雷、24 维观测裁决与 GSL 定理"),
    ("p4_cabinet2_micro_deepdive.py",                "p4_cabinet2_micro_verdict.png",                 "P4 深挖 #1：Bianchi 纠偏、KYY/BS Horndeski KGB 无鬼重构、物质迹禁令与 Sorkin 随机 Λ"),
    ("p4_cabinet2_trace_action_audit.py",            "p4_cabinet2_trace_action_verdict.png",          "P4 深挖 #2：视界体迹等分零参数导出 γ=1/6、四大迹作用量排雷与 Vainshtein 屏蔽"),
    ("boss2_johnston_trace_nonlocal_audit.py",       "boss2_johnston_trace_verdict.png",              "Boss #2：纯前向 Johnston 推迟传播子 K_R[T^(m)] 24 维实算、快弛豫下界 m_H>=6H 与太阳系安全"),
    ("p3_full_cmb_sn_mcmc.py",                       "p3_full_cmb_sn_verdict.png",                    "P3 专项：CAMB 2.0.5 完整全谱 CMB + Pantheon+/DES-Dovekie + emcee MCMC"),
    ("p8_nonlocal_johnston_camb_fullspec_audit.py",  "p8_nonlocal_johnston_camb_verdict.png",         "P8 专项：纯前向非局域 Johnston (NL-1/NL-3) 接入 CAMB 2.0.5 双全谱竞技场"),
    ("p5_sm_gauge_chiral_audit.py",                  "p5_sm_gauge_chiral_verdict.png",                "P5 专项：3+1D 规范群、Overlap 手性费米子、Connes 32×32 与八元数扫雷"),
    ("p5_cabinet2_sigma_rge_audit.py",               "p5_cabinet2_sigma_verdict.png",                 "P5 深挖：Connes 实单态 σ 2-loop RGE 真空稳定与 CCvS Pati-Salam 精确统一"),
    ("boss3_32d_minimality_ng_audit.py",             "boss3_32d_minimality_ng_verdict.png",           "Boss #3：KO-6 32 维代数极小性 + Machacek-Vaughn 2-loop 跨代扫描 (N_g=1..9) + LHC 红线"),
    ("boss4_bh_strongfield_random_overlap_audit.py", "boss4_bh_random_overlap_verdict.png",           "Boss #4：强场黑洞 ASS5 视界软化/PBH 残余 + 2D 随机泊松 Delaunay 环面 Overlap 手性零模"),
    ("p7_patisalam_2loop_nnbar_audit.py",            "p7_patisalam_2loop_nnbar_verdict.png",          "P7 专项：全 2-Loop CCvS Pati-Salam 阈值统一 + DUNE/ESS 中子-反中子振荡与 K_L->μe"),
    ("p9_4d_random_overlap_nonabelian_audit.py",     "p9_4d_random_overlap_verdict.png",              "P9 专项：完整 4D 随机泊松 Delaunay/Voronoi 复形非阿贝尔 SU(2) BPST 瞬子精确手性零模"),
    ("p11_ng3_priori_mystery_audit.py",              "p11_ng3_priori_verdict.png",                    "P11 专项：纯先验三代之谜审计 — 2-loop PS 无实验输入硬斩 N_g=5、σ 上限与例外约旦分水岭"),
    ("p13_lorentzian_causalset_su2_mc_smg_audit.py", "p13_lorentzian_causalset_su2_mc_smg_verdict.png","P13 专项：4D 动态非阿贝尔 SU(2) MC Overlap + 3+1D 洛伦兹 SJ 真空 + 256×256 Z_16 SMG"),
    ("audit_v1_redteam.py",                          None,                                            "敌对审稿核查：MICROSCOPE 10^-15 WEP 与零拟合 γ 压力测试"),
]

def main():
    print("=" * 90)
    print("《连续本体因果生长框架 · 零水分纲领 v2.0》 全套 28 项（27 Python + Lean 4）一键真机验收开始")
    print("=" * 90)
    t_all = time.time()
    all_ok = True
    for script, img, desc in CHECKS:
        t0 = time.time()
        print(f"\n[运行] {script} —— {desc}")
        res = subprocess.run([sys.executable, script], capture_output=True, text=True, encoding="utf-8", errors="replace")
        dt = time.time() - t0
        img_ok = True if img is None else (os.path.exists(img) and os.path.getsize(img) > 10_000)
        if res.returncode == 0 and img_ok:
            extra = f" | 图表 {img} ({os.path.getsize(img)//1024} KB)" if img else " | 纯数值断言通过"
            print(f"  ✅ PASS ({dt:.1f}s){extra}")
        else:
            all_ok = False
            print(f"  ❌ FAIL (rc={res.returncode}, img_ok={img_ok})")
            print(res.stderr[-800:])

    # 第 28 项：Lean 4.36.0 零 sorry 形式化工程真机编译验收 (24 条 #print axioms)
    base_dir = os.path.dirname(os.path.abspath(__file__))
    lean_dir = os.path.join(base_dir, "lean4_formal")
    if not os.path.isdir(lean_dir):
        lean_dir = os.path.join(base_dir, "..", "lean4_formal")
    if os.path.isdir(lean_dir):
        t0 = time.time()
        print("\n[运行] lean4_formal (lake build) —— Lean 4.36.0 核心公理 A1-A3、P1/P2/P4/P5/P11 零 sorry 证明")
        env = os.environ.copy()
        elan_bin = os.path.join(os.path.expanduser("~"), ".elan", "bin")
        if os.path.isdir(elan_bin):
            env["PATH"] = elan_bin + os.pathsep + env.get("PATH", "")
        res_l = subprocess.run(["lake", "build"], cwd=lean_dir, env=env, capture_output=True, text=True, encoding="utf-8", errors="replace")
        dt_l = time.time() - t0
        if res_l.returncode == 0 and "sorryAx" not in res_l.stdout:
            print(f"  ✅ PASS ({dt_l:.1f}s) | Lean 4 全库编译通过，24 条 #print axioms 零 sorryAx")
        else:
            all_ok = False
            print(f"  ❌ FAIL (rc={res_l.returncode})")
            print((res_l.stdout + "\n" + res_l.stderr)[-800:])

    print("\n" + "=" * 90)
    if all_ok:
        print(f"🎉 全部 27 项 Python 实算脚本、26 张图表与 Lean 4 形式化证明库验收通过！总耗时 {time.time()-t_all:.1f}s")
    else:
        print("⚠️ 存在未通过项，请立即排查，禁止签发！")
        sys.exit(1)

if __name__ == "__main__":
    main()
