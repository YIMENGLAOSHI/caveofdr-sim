# caveofdr-sim — OFDR 形状传感全链仿真（garden-feasibility 02 号执行线）

> [!NOTE]
> **📌 仓库状态** · 🟢 活跃 · `Python` · 最近推送 2026-12-24 · 提交历史见 [commits](https://github.com/YIMENGLAOSHI/caveofdr-sim/commits/main) · **research-os 方法与执行线**
> 🏠 [账户主页](https://github.com/YIMENGLAOSHI) ｜ 🗂 [全目录 garden-index](https://github.com/YIMENGLAOSHI/garden-index) ｜ 📜 [运营登记 garden-registry](https://github.com/YIMENGLAOSHI/garden-registry)

四芯应变 → κ/φ 反演 → 精确螺旋积分 → 3D 形状重建的零硬件全链。
零第三方依赖（Python 3.8+），判据冻结于代码。

## 一键复现

```
python tools/ofdr_shape_sim.py        # J1-J4
python -m unittest discover tests     # 8 tests
```

## 核心结论（docs/RESULTS.md）

- 测量链零假象：无噪重建误差 **2.0e-15 m**（机器精度）。
- **657 μm 采样离散化下限 0.00% ≤ 0.63%**：Liu 2025 主张不被离散化反证。
- **扭转补偿方向性量化**：50% 扭转误差放大误差 9.6e5 倍（τ=0 负对照恒同）。
- 途中修掉 4 条测量假象（欧拉步进/索引截断/对齐弦向/负对照噪声污染），
  判据全程未动（docs/审计方法.md 附排查记录）。

## 目录

- `tools/ofdr_shape_sim.py` — 全链仿真
- `docs/` — 审计方法（含假象排查）与结论
- `external/` — C-OF2 外协五件套（10 m CaveOFDR 实测，EXTERNAL_NOT_RUN）
- `tests/` — 8 项 unittest
