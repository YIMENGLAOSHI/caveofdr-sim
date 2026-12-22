#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""caveofdr-sim 测试（零第三方依赖）。"""
import math
import os
import sys
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "tools"))

import ofdr_shape_sim as o


class TestForwardInverse(unittest.TestCase):
    def test_inverse_exact(self):
        """应变反演：(kappa, phi) 精确恢复（最小二乘）。"""
        for phi in (0.0, 1.0, 2.5, -1.2):
            st = o.forward_strains(17.24, phi)
            k, p = o.inverse_kappa_phi(st)
            self.assertAlmostEqual(k, 17.24, places=9)
            self.assertAlmostEqual(p, phi, places=9)

    def test_zero_curvature(self):
        st = o.forward_strains(0.0, 0.7)
        k, _ = o.inverse_kappa_phi(st)
        self.assertAlmostEqual(k, 0.0, places=12)


class TestChain(unittest.TestCase):
    def test_negative_control_j1(self):
        """J1：无噪无扭 -> 误差 < 1e-6 L。"""
        e, L = o.run_chain(strain_noise=0.0, tau_error_frac=0.0)
        self.assertLess(e, 1e-6 * L)

    def test_j2_discretization_floor(self):
        """J2：657 um 采样离散化下限 <= 0.63%。"""
        e, L = o.run_chain(n_samples=657, strain_noise=0.0)
        self.assertLessEqual(e / L, 0.0063)

    def test_j3_twist_compensation(self):
        """J3：50% 扭转误差使误差放大 >=10 倍。"""
        ec, _ = o.run_chain(strain_noise=1e-9, tau_error_frac=0.0)
        eu, _ = o.run_chain(strain_noise=1e-9, tau_error_frac=0.5)
        self.assertGreaterEqual(eu / ec, 10.0)

    def test_j3_negative_control(self):
        """J3 负对照：tau=0 时扭转误差不起作用（零噪声）。"""
        ea, _ = o.run_chain(radius=0.05, pitch=0.0, strain_noise=0.0,
                            tau_error_frac=0.5)
        eb, _ = o.run_chain(radius=0.05, pitch=0.0, strain_noise=0.0,
                            tau_error_frac=0.0)
        self.assertLess(abs(ea - eb), 1e-12)

    def test_j4_noise_monotone(self):
        """J4：误差随应变噪声单调不减（3 种子均值）。"""
        errs = []
        for sig in (0.0, 1e-10, 1e-9, 1e-8):
            es = [o.run_chain(strain_noise=sig, seed=s)[0] for s in (42, 43, 44)]
            errs.append(sum(es) / 3)
        for i in range(len(errs) - 1):
            self.assertLessEqual(errs[i], errs[i + 1] + 1e-15)


class TestAlign(unittest.TestCase):
    def test_to_frenet_coords_identity(self):
        """对齐函数：起点即原点、首段沿 e1（解析标架）。"""
        pts = [(0, 0, 0), (0.1, 0, 0), (0.2, 0, 0)]
        out = o.to_frenet_coords(pts, T0=[1, 0, 0], N0=[0, 1, 0])
        self.assertAlmostEqual(out[2][0], 0.2, places=12)


if __name__ == "__main__":
    unittest.main()
