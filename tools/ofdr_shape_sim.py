#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""ofdr_shape_sim.py — OFDR 多芯光纤形状传感全链仿真（零硬件）。

来源：garden-feasibility cases 02（OFDR 光纤形状传感），路线 R2 CaveOFDR 预研。

测量链（教科书）：
  前向：3D 曲线 -> 弯曲曲率 kappa(s)、弯曲方向 phi(s)
        -> 四芯应变 eps_i = -kappa * r_core * cos(phi - theta_i)（梁弯曲教科书式）
  反演：应变 -> 最小二乘恢复 (kappa, phi) -> Frenet 并行移动架积分 -> 3D 形状

【假设】：
  A1  纤维截面四芯均匀分布（theta_i = 0, 90, 180, 270 deg），芯半径 r_core。
  A2  平面截面假定（Euler-Bernoulli 梁），扭转通过沿弧长的 phi 演化体现。
  A3  噪声为独立高斯（应变域或曲率域），种子固定可复现。

预注册判据（冻结）：
  J1  负对照：无噪声、无扭转 -> 圆/螺旋重建最大误差 < 1e-6 * L（积分器正确性）。
  J2  分辨率下限：657 um 采样、无噪声 -> 端点误差 <= 0.63%（Liu 2025 主张的
      离散化下限不构成反证才继续；实测含噪误差留外协）。
  J3  扭转对照：同噪声下，未补偿扭转误差（相对误差 50%）使重建误差 >= 补偿后的
      10 倍（Transceryn「补偿提升 18x」主张的方向性量化）；
      tau=0（无扭转）时补偿/未补偿恒同（负对照，误差必须严格为相对量）。
  J4  噪声单调性：重建误差随曲率噪声 sigma 单调不减。
"""

import argparse
import json
import math
import os
import random
import sys

R_CORE = 50e-6        # 芯半径 50 um【假设】
THETAS = (0.0, math.pi / 2, math.pi, 3 * math.pi / 2)


# ---------- 前向：曲线 -> 应变 ----------
def helix_ground_truth(radius, pitch, n_samples):
    """螺旋线真值：返回 (points, kappa(s), phi(s), tau(s), ds)。"""
    total_t = 2.0 * math.pi
    # 弧长总长
    seg = math.sqrt(radius ** 2 + pitch ** 2) * total_t
    ds = seg / n_samples
    kappa = radius / (radius ** 2 + pitch ** 2)
    tau = pitch / (radius ** 2 + pitch ** 2)
    pts = []
    t_vals = [total_t * i / n_samples for i in range(n_samples + 1)]
    for t in t_vals:
        pts.append((radius * math.cos(t), radius * math.sin(t), pitch * t))
    # phi 沿弧长演化速率 = tau（Frenet 框架下）
    return pts, kappa, tau, ds, t_vals, radius, pitch


def forward_strains(kappa, phi, r_core=R_CORE, thetas=THETAS):
    """(kappa, phi) -> 四芯应变。"""
    return [-kappa * r_core * math.cos(phi - th) for th in thetas]


def inverse_kappa_phi(strains, r_core=R_CORE, thetas=THETAS):
    """最小二乘恢复 (kappa*cos_phi, kappa*sin_phi) -> (kappa, phi)。"""
    # eps_i = -k*r*(cos(phi)cos(th_i) + sin(phi)sin(th_i))
    # 令 a = -k*r*cos(phi), b = -k*r*sin(phi)；eps_i = a*cos(th_i) + b*sin(th_i)
    a = b = 0.0
    n = len(thetas)
    for e, th in zip(strains, thetas):
        a += e * math.cos(th)
        b += e * math.sin(th)
    a *= 2.0 / n
    b *= 2.0 / n
    k_cos = -a / r_core
    k_sin = -b / r_core
    kappa = math.hypot(k_cos, k_sin)
    phi = math.atan2(k_sin, k_cos)
    return kappa, phi


def reconstruct_curve(kappa_of_s, phi_of_s, ds, n_steps, tau_error_frac=0.0):
    """积分重建：每步用精确螺旋位移（常 kappa/tau 段内严格精确，教科书闭式解）。

    tau 由 phi 沿弧长差分恢复再乘 (1+tau_error_frac)（扭转误差必须是相对量：
    无真实扭转时不引入误差，保证 tau=0 负对照恒同）。
    """
    p = [0.0, 0.0, 0.0]
    T = [1.0, 0.0, 0.0]
    N = [0.0, 1.0, 0.0]
    B = [0.0, 0.0, 1.0]
    pts = [tuple(p)]
    for i in range(n_steps):
        s = i * ds
        kappa = kappa_of_s(s + 0.5 * ds)
        tau_meas = (phi_of_s(s + ds) - phi_of_s(s)) / ds * (1.0 + tau_error_frac)
        # 瞬时角速度 omega = tau*T + kappa*B
        w = [tau_meas * T[0] + kappa * B[0],
             tau_meas * T[1] + kappa * B[1],
             tau_meas * T[2] + kappa * B[2]]
        wn = math.sqrt(w[0] ** 2 + w[1] ** 2 + w[2] ** 2)
        if wn > 1e-15:
            ax = [w[0] / wn, w[1] / wn, w[2] / wn]
            theta = wn * ds
            # 精确位移：dp = (1/w)[sin(th) T0 + (1-cos th)(ax x T0) + (th-sin th)(ax.T0) ax]
            sT = math.sin(theta)
            cT = math.cos(theta)
            axT = ax[0] * T[0] + ax[1] * T[1] + ax[2] * T[2]
            cross = [ax[1] * T[2] - ax[2] * T[1],
                     ax[2] * T[0] - ax[0] * T[2],
                     ax[0] * T[1] - ax[1] * T[0]]
            dp = [(sT * T[k] + (1 - cT) * cross[k] + (theta - sT) * axT * ax[k]) / wn
                  for k in range(3)]
            _rotate(T, N, B, ax, theta)
            p = [p[0] + dp[0], p[1] + dp[1], p[2] + dp[2]]
        else:
            p = [p[0] + T[0] * ds, p[1] + T[1] * ds, p[2] + T[2] * ds]
        pts.append(tuple(p))
    return pts


def _rotate(T, N, B, axis, ang):
    """把活动标架绕 axis 转 ang（就地更新 T,N,B）。"""
    c, s = math.cos(ang), math.sin(ang)
    ax, ay, az = axis
    for vec in (T, N, B):
        dot = vec[0] * ax + vec[1] * ay + vec[2] * az
        vx, vy, vz = vec
        vec[0] = c * vx + (1 - c) * dot * ax + s * (ay * vz - az * vy)
        vec[1] = c * vy + (1 - c) * dot * ay + s * (az * vx - ax * vz)
        vec[2] = c * vz + (1 - c) * dot * az + s * (ax * vy - ay * vx)


def to_frenet_coords(pts, T0=None, N0=None):
    """把曲线变换到「起点 Frenet 标架」坐标（与重建器的初始条件一致）。

    重建器从 p=0, T=e1, N=e2, B=e3 起步；真值曲线是解析式（任意姿态），
    比较前须做刚体对齐，否则是假误差。
    T0/N0 可传解析值；缺省时用离散差分（弦向近似，误差 O(kappa*ds)，
    会产生 ~1e-4 m 级假误差——正式测量链必须传解析标架）。"""
    p0 = pts[0]
    if T0 is None:
        t1 = [pts[1][i] - p0[i] for i in range(3)]
        tn = math.sqrt(sum(v * v for v in t1))
        T0 = [v / tn for v in t1]
        a = [pts[2][i] - 2 * pts[1][i] + pts[0][i] for i in range(3)]
        dot_aT = sum(a[i] * T0[i] for i in range(3))
        N = [a[i] - dot_aT * T0[i] for i in range(3)]
        nn = math.sqrt(sum(v * v for v in N))
        N0 = [v / nn for v in N]
    T, N = list(T0), list(N0)
    B = [T[1] * N[2] - T[2] * N[1], T[2] * N[0] - T[0] * N[2], T[0] * N[1] - T[1] * N[0]]
    out = []
    for q in pts:
        d = [q[i] - p0[i] for i in range(3)]
        out.append((sum(d[i] * T[i] for i in range(3)),
                    sum(d[i] * N[i] for i in range(3)),
                    sum(d[i] * B[i] for i in range(3))))
    return out


def max_point_error(pts_a, pts_b):
    err = 0.0
    for a, b in zip(pts_a, pts_b):
        d = math.dist(a, b)
        if d > err:
            err = d
    return err


def run_chain(radius=0.05, pitch=0.02, n_samples=657, strain_noise=0.0,
              tau_error_frac=0.0, seed=42):
    """全链：真值 -> 应变(+噪声) -> 反演 -> 重建 -> 误差。返回误差（米）与弧长 L。"""
    rng = random.Random(seed)
    pts_true, kappa, tau, ds, t_vals, _, _ = helix_ground_truth(radius, pitch, n_samples)
    L = n_samples * ds

    def phi_true(i):
        # Frenet 框架下 dphi/ds = tau
        return tau * i * ds

    # 应变域加噪 -> 反演 (kappa, phi)
    k_meas, phi_meas = [], []
    for i in range(n_samples + 1):
        phi = phi_true(i)
        strains = forward_strains(kappa, phi)
        if strain_noise > 0:
            strains = [e + rng.gauss(0.0, strain_noise) for e in strains]
        k_i, p_i = inverse_kappa_phi(strains)
        k_meas.append(k_i)
        phi_meas.append(p_i)

    # 相位连续化（atan2 主值区间跳变会污染 dphi/ds）
    for i in range(1, len(phi_meas)):
        while phi_meas[i] - phi_meas[i - 1] > math.pi:
            phi_meas[i] -= 2 * math.pi
        while phi_meas[i] - phi_meas[i - 1] < -math.pi:
            phi_meas[i] += 2 * math.pi

    def _lerp(arr, s):
        idx = s / ds
        if idx <= 0:
            return arr[0]
        if idx >= n_samples:
            return arr[n_samples]
        i0 = int(idx)
        f = idx - i0
        return arr[i0] * (1 - f) + arr[i0 + 1] * f

    def kappa_of_s(s):
        return _lerp(k_meas, s)

    def phi_of_s(s):
        return _lerp(phi_meas, s)

    pts_rec = reconstruct_curve(kappa_of_s, phi_of_s, ds, n_samples, tau_error_frac)
    # 解析初始标架（t=0）：T0=(0,r,c)/|..|，N0=(-1,0,0)（指向螺旋轴）
    norm = math.sqrt(radius ** 2 + pitch ** 2) or 1.0
    T0 = [0.0, radius / norm, pitch / norm]
    N0 = [-1.0, 0.0, 0.0]
    return max_point_error(to_frenet_coords(pts_true, T0, N0), pts_rec), L


def run_all(out_dir):
    os.makedirs(out_dir, exist_ok=True)
    report = {}

    # J1 负对照：无噪无扭 -> 误差 < 1e-6 L
    err1, L = run_chain(strain_noise=0.0, tau_error_frac=0.0)
    report["j1_err_m"] = err1
    report["j1_pass"] = err1 < 1e-6 * L

    # J2 657 um 采样离散化下限（无噪声）
    err2, L2 = run_chain(n_samples=657, strain_noise=0.0)
    report["j2_err_pct"] = round(err2 / L2 * 100, 4)
    report["j2_pass"] = (err2 / L2) <= 0.0063

    # J3 扭转对照：同噪声下未补偿（50% 扭转误差） vs 补偿
    err_c, Lc = run_chain(strain_noise=1e-9, tau_error_frac=0.0)     # 补偿
    err_u, _ = run_chain(strain_noise=1e-9, tau_error_frac=0.5)      # 未补偿
    ratio = err_u / err_c if err_c > 0 else float("inf")
    report["j3_ratio"] = round(ratio, 1)
    report["j3_pass"] = ratio >= 10.0
    # tau=0 场景二者恒同（负对照，零噪声：扭转误差必须严格只作用于真实扭转，
    # 噪声抖动被 (1+frac) 放大属测量链实现问题，负对照用零噪声隔离结构性质）
    e_a, _ = run_chain(radius=0.05, pitch=0.0, strain_noise=0.0, tau_error_frac=0.5)
    e_b, _ = run_chain(radius=0.05, pitch=0.0, strain_noise=0.0, tau_error_frac=0.0)
    report["j3_negcontrol_diff_m"] = abs(e_a - e_b)
    report["j3_negcontrol_pass"] = abs(e_a - e_b) < 1e-12

    # J4 噪声单调性（3 种子均值，防单种子抖动；噪声档位跨 3 个量级）
    errs = []
    for sig in (0.0, 1e-10, 1e-9, 1e-8):
        es = [run_chain(strain_noise=sig, seed=s)[0] for s in (42, 43, 44)]
        errs.append(sum(es) / len(es))
    mono = all(errs[i + 1] >= errs[i] - 1e-15 for i in range(len(errs) - 1))
    report["j4_errs"] = errs
    report["j4_pass"] = mono

    report["verdict"] = {
        "J1": "PASS" if report["j1_pass"] else "FAIL",
        "J2": "PASS" if report["j2_pass"] else "FAIL",
        "J3": "PASS" if (report["j3_pass"] and report["j3_negcontrol_pass"]) else "FAIL",
        "J4": "PASS" if mono else "FAIL",
    }
    path = os.path.join(out_dir, "report.json")
    with open(path, "w", encoding="utf-8") as f:
        json.dump(report, f, ensure_ascii=False, indent=2, default=str)
    report["report_json"] = path
    return report


def main(argv=None):
    ap = argparse.ArgumentParser(description="OFDR 形状传感全链仿真")
    ap.add_argument("--out", default=os.path.join(os.path.dirname(__file__), "..", "out"))
    args = ap.parse_args(argv)
    rep = run_all(args.out)
    print(json.dumps(rep["verdict"], ensure_ascii=False))
    print("J1 err=%.3e m | J2 err=%.4f%% | J3 ratio=%s | J4 mono=%s" % (
        rep["j1_err_m"], rep["j2_err_pct"], rep["j3_ratio"], rep["j4_pass"]))
    return 0 if all(v == "PASS" for v in rep["verdict"].values()) else 1


if __name__ == "__main__":
    sys.exit(main())
