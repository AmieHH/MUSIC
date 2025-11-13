# plot_tdoa_curves_simple.py
# 读取 delay_music_tdoa.csv，横轴 num_id，纵轴 ns，绘制 11 条 TDOA 曲线

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

# 固定文件名（不提供任何命令行选项）
INPUT_CSV = "delay_music_tdoa.csv"
OUTPUT_PNG = "tdoa_plot.png"
TITLE = "TDOA vs Sample Index (ns)"

# 读取 CSV
df = pd.read_csv(INPUT_CSV)

# 必要列名（固定 11 条）
cols = ["num_id"] + [f"TDOA{i}_ns" for i in range(1, 12)]
missing = [c for c in cols if c not in df.columns]
if missing:
    raise ValueError(f"CSV 缺少列: {missing}（需要列: {cols}）")

# 转为数值（空值/非法自动变 NaN）
for c in cols[1:]:
    df[c] = pd.to_numeric(df[c], errors="coerce")

# 按 num_id 排序，保证横轴顺序
df = df.sort_values("num_id").reset_index(drop=True)

x = df["num_id"].to_numpy()

# 画图
plt.figure(figsize=(10, 5.5))
for i in range(1, 12):  # 1..11
    y = df[f"TDOA{i}_ns"].to_numpy(dtype=float)
    # NaN 会导致该段断线；用折线看整体随样本变化的趋势
    plt.plot(x, y, linewidth=1.2)

plt.xlabel("Sample index (num_id)")
plt.ylabel("TDOA (ns)")
plt.title(TITLE)
plt.grid(True, alpha=0.3)
plt.tight_layout()

plt.savefig(OUTPUT_PNG, dpi=160, bbox_inches="tight")
print(f"[Saved] {OUTPUT_PNG}")
plt.show()
