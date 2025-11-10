# hbond_plot.py
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import argparse

def load_hbonds(path):
    """XVGから時間(ns)とHB本数を読み込み"""
    arr = np.loadtxt(path, comments=('@', '#'))
    if arr.ndim == 1:  # 1行だけの保険
        arr = arr.reshape(1, -1)
    return pd.DataFrame({"Time (ns)": arr[:, 0], "#HB": arr[:, 1]})

def moving_avg(df, win):
    if win <= 1:
        return df.copy()
    out = df.copy()
    out["#HB"] = out["#HB"].rolling(window=win, min_periods=1, center=True).mean()
    return out

def main(file_bes, file_kkl35, win=1, out_png=None):
    bes = load_hbonds(file_bes)
    kkl = load_hbonds(file_kkl35)

    # 共通時間窓（重なり部分のみ）
    tmin = max(bes["Time (ns)"].min(), kkl["Time (ns)"].min())
    tmax = min(bes["Time (ns)"].max(), kkl["Time (ns)"].max())
    bes = bes[(bes["Time (ns)"] >= tmin) & (bes["Time (ns)"] <= tmax)]
    kkl = kkl[(kkl["Time (ns)"] >= tmin) & (kkl["Time (ns)"] <= tmax)]

    # オプション：移動平均
    if win > 1:
        bes = moving_avg(bes, win)
        kkl = moving_avg(kkl, win)

    # 描画（タイトルなし）
    plt.figure(figsize=(8,5))
    plt.plot(bes["Time (ns)"], bes["#HB"], label="BES", color="limegreen", linewidth=2 if win>1 else 1)
    plt.plot(kkl["Time (ns)"], kkl["#HB"], label="KKL-35", color="deepskyblue", linewidth=2 if win>1 else 1)
    plt.xlabel("Time (ns)", fontsize=16)
    plt.ylabel("Hydrogen Bonds (Number)", fontsize=16)
    plt.ylim(top=10)  
    plt.legend(fontsize=14, loc="upper right")  # ★ 右上に凡例
    plt.tick_params(labelsize=14)
    plt.grid(True)
    plt.tight_layout()
    if out_png:
        plt.savefig(out_png, dpi=300)
    plt.show()

if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="Plot protein–ligand H-bonds from GROMACS .xvg")
    ap.add_argument("--bes", default="hydrogen-bonds_BES.xvg", help="BES .xvg path")
    ap.add_argument("--kkl35", default="hydrogen-bonds_KKL35.xvg", help="KKL-35 .xvg path")
    ap.add_argument("--ma", type=int, default=1, help="moving average window (points). 1 = no smoothing")
    ap.add_argument("--out", default=None, help="output PNG path (optional)")
    args = ap.parse_args()
    main(args.bes, args.kkl35, win=args.ma, out_png=args.out)
