import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

def load_xvg(filepath):
    """XVGを安全に読み込み、nm→Å へ単位変換"""
    arr = np.loadtxt(filepath, comments=('@', '#'), usecols=(0, 1))
    df = pd.DataFrame(arr, columns=["Time (ns)", "RMSD (nm)"])
    df["RMSD (Å)"] = df["RMSD (nm)"] * 10.0
    return df[["Time (ns)", "RMSD (Å)"]]

# データ読み込み
bes = load_xvg("rmsd_BES.xvg")
kkl35 = load_xvg("rmsd_KKL35.xvg")

# 共通時間窓
tmax = min(bes["Time (ns)"].max(), kkl35["Time (ns)"].max())
bes = bes[bes["Time (ns)"] <= tmax]
kkl35 = kkl35[kkl35["Time (ns)"] <= tmax]

# 描画
plt.figure(figsize=(8,5))
plt.plot(bes["Time (ns)"], bes["RMSD (Å)"], label="BES", color="limegreen", linewidth=2)
plt.plot(kkl35["Time (ns)"], kkl35["RMSD (Å)"], label="KKL-35", color="deepskyblue", linewidth=2)
plt.xlabel("Time (ns)", fontsize=16)
plt.ylabel("RMSD (Å)", fontsize=16)
plt.legend(fontsize=14)
plt.tick_params(labelsize=14)  # 目盛りの文字サイズ
plt.grid(True)
plt.tight_layout()
plt.show()
