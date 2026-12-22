# 外协方法 — C-OF2

1. **硬件**：四芯 MCF 10 m（Thorlabs 级）+ FBG/OFDR 解调（自研扫频源或借用 Luna）。
2. **标准夹具**：5 个已知曲率弧形（3D 打印），重建误差对解析真值（E-J1）。
3. **洞穴段**：入口 10 m 布纤，10 次重复测形状（E-J2）。
4. **模型验证**：实测应变噪声谱 → 代入 `tools/ofdr_shape_sim.py` → 预测 vs 实测（E-J3）。
5. **溯源**：原始应变文件 SHA256 登记 data_template.csv。
