# rmsf_A_B_plot.py
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

def load_rmsf(filepath):
    """XVGのRMSFを読み込み（nm→Å）、先頭2列のみ使用"""
    arr = np.loadtxt(filepath, comments=('@', '#'), usecols=(0, 1))
    df = pd.DataFrame(arr, columns=["Residue", "RMSF (nm)"])
    df["RMSF (Å)"] = df["RMSF (nm)"] * 10.0
    return df[["Residue", "RMSF (Å)"]]

def split_ab_by_drop(df):
    """
    x軸が 4→…→475 → 4→…→475 と続く想定。
    Residue が“減少”する最初の地点で A/B を分割。
    """
    diffs = np.diff(df["Residue"].values)
    drop_idx = np.where(diffs < 0)[0]
    if len(drop_idx) == 0:
        # 分割点がない場合は全体をAとして返す
        return df.copy(), pd.DataFrame(columns=df.columns)
    split_at = drop_idx[0] + 1
    return df.iloc[:split_at].copy(), df.iloc[split_at:].copy()

def plot_rmsf_ab(path_bes, path_kkl35, out_png=None):
    bes = load_rmsf(path_bes)
    kkl = load_rmsf(path_kkl35)

    bes_a, bes_b = split_ab_by_drop(bes)
    kkl_a, kkl_b = split_ab_by_drop(kkl)

    plt.figure(figsize=(9, 5.5))

    # BES: 黄緑系
    if not bes_a.empty:
        plt.plot(bes_a["Residue"], bes_a["RMSF (Å)"], label="BES A Chain", color="limegreen", linewidth=2)
    if not bes_b.empty:
        plt.plot(bes_b["Residue"], bes_b["RMSF (Å)"], label="BES B Chain", color="forestgreen", linewidth=2)

    # KKL35: 水色系
    if not kkl_a.empty:
        plt.plot(kkl_a["Residue"], kkl_a["RMSF (Å)"], label="KKL-35 A Chain", color="deepskyblue", linewidth=2)
    if not kkl_b.empty:
        plt.plot(kkl_b["Residue"], kkl_b["RMSF (Å)"], label="KKL-35 B Chain", color="dodgerblue", linewidth=2)

    plt.xlabel("Residue", fontsize=16)
    plt.ylabel("RMSF (Å)", fontsize=16)
    plt.legend(fontsize=12, ncol=2)
    plt.tick_params(labelsize=14)
    plt.grid(True)
    plt.tight_layout()

    if out_png:
        plt.savefig(out_png, dpi=300)
    plt.show()

if __name__ == "__main__":
    # 必要に応じてファイル名を変更
    plot_rmsf_ab("rmsf_BES.xvg", "rmsf_KKL35.xvg", out_png="RMSF_A_B_split.png")
