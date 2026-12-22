#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""analyze_ofdr_external.py — 外协 OFDR 实测一键分析（E-J1/E-J3）。

用法: python analyze_ofdr_external.py external/data.csv
EXTERNAL_NOT_RUN：数据未到时打印状态并退出码 2。
"""
import csv
import os
import sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "tools"))
import ofdr_shape_sim as o  # noqa: E402


def main(argv=None):
    argv = argv or sys.argv[1:]
    if not argv:
        print("（EXTERNAL_NOT_RUN：CaveOFDR 实测数据未到）")
        return 2
    with open(argv[0], encoding="utf-8-sig") as f:
        rows = list(csv.DictReader(f))
    by_shape = defaultdict(list)
    for r in rows:
        try:
            by_shape[r["shape_id"]].append(float(r["error_pct"]))
        except (KeyError, ValueError):
            continue
    ok = True
    for sid, errs in by_shape.items():
        m = sum(errs) / len(errs)
        print("shape %s: mean %.3f%% (n=%d)" % (sid, m, len(errs)))
        if m > 0.63:
            ok = False
    print("E-J1:", "复核通过" if ok else "偏差超阈 -> 不可比/主张降级")
    # E-J3：实测噪声 -> 仿真预测
    noises = [float(r["noise_strain"]) for r in rows
              if r.get("noise_strain") not in (None, "")]
    if noises:
        sig = sum(noises) / len(noises)
        pred, L = o.run_chain(strain_noise=sig)
        print("E-J3: 实测噪声 %.2e -> 仿真预测误差 %.4f%%（对实测差 <=2x 判通过）"
              % (sig, pred / L * 100))
    return 0


if __name__ == "__main__":
    sys.exit(main())
