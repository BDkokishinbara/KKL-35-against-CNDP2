import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

def load_rg_xvg_ps_to_ns(path):
    """Rogの.xvgを読み込み、ps→ns、nm→Åに変換"""
    arr = np.loadtxt(path, comments=('@', '#'), usecols=(0, 1))
    df = pd.DataFrame(arr, columns=["Time (ps)", "Rg (nm)"])
    df["Time (ns)"] = df["Time (ps)"] / 1000.0
    df["Rg (Å)"] = df["Rg (nm)"] * 10.0
    return df[["Time (ns)", "Rg (Å)"]]

# ファイル読み込み
rg_bes = load_rg_xvg_ps_to_ns("gyrate_BES.xvg")
rg_kkl35 = load_rg_xvg_ps_to_ns("gyrate_KKL35.xvg")

# 共通時間窓
tmax = min(rg_bes["Time (ns)"].max(), rg_kkl35["Time (ns)"].max())
rg_bes_c = rg_bes[rg_bes["Time (ns)"] <= tmax]
rg_kkl35_c = rg_kkl35[rg_kkl35["Time (ns)"] <= tmax]

# プロット
plt.figure(figsize=(8,5))
plt.plot(rg_bes_c["Time (ns)"], rg_bes_c["Rg (Å)"], label="BES", color="limegreen", linewidth=2)
plt.plot(rg_kkl35_c["Time (ns)"], rg_kkl35_c["Rg (Å)"], label="KKL-35", color="deepskyblue", linewidth=2)
plt.xlabel("Time (ns)", fontsize=16)
plt.ylabel("RoG (Å)", fontsize=16)
plt.legend(fontsize=14)
plt.tick_params(labelsize=14)
plt.grid(True)
plt.tight_layout()
plt.show()
