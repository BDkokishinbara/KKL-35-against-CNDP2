# -*- coding: utf-8 -*-
# Per-residue MMPBSA: ΔG ≤ -0.5 kcal/mol（BES or KKL35 のどちらか）を満たす残基
# を全件から抽出し、max(|ΔG_BES|, |ΔG_KKL35|) の強さで上位20を可視化
# 出力: PNG 図 & CSV データ（リガンド L: は除外）

import csv
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

# 高品質な出力のための設定
plt.rcParams['figure.dpi'] = 300
plt.rcParams['savefig.dpi'] = 600
plt.rcParams['font.size'] = 12
plt.rcParams['axes.linewidth'] = 1.2
plt.rcParams['lines.linewidth'] = 2
plt.rcParams['svg.fonttype'] = 'none'  # SVGでフォントをベクター化
plt.rcParams['pdf.fonttype'] = 42     # PDFでフォントをベクター化
plt.rcParams['ps.fonttype'] = 42      # PostScriptでフォントをベクター化
plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['font.sans-serif'] = ['Arial', 'DejaVu Sans', 'Liberation Sans', 'Bitstream Vera Sans', 'sans-serif']

# ========= 入力ファイル =========
FILE_BES = Path("FINAL_DECOMP_MMPBSA_BES.dat")      # 例: /path/to/FINAL_DECOMP_MMPBSA_BES.dat
FILE_KKL = Path("FINAL_DECOMP_MMPBSA_KKL35.dat")    # 例: /path/to/FINAL_DECOMP_MMPBSA_KKL35.dat

# ========= 出力ファイル =========
OUT_PNG = Path("BES_KKL35_per_residue_le-0.5_top20.png")
OUT_SVG = Path("BES_KKL35_per_residue_le-0.5_top20.svg")
OUT_CSV = Path("BES_KKL35_per_residue_le-0.5_top20.csv")

# ========= パラメータ（必要に応じて調整） =========
NEG_THRESHOLD = -0.5     # フィルタ: ΔG ≤ -0.5 kcal/mol（どちらか一方で満たせば残す）
TOP_N = 20               # 上位本数
BAR_H = 0.35             # 棒の太さ
LABEL_FS = 18            # 数値ラベルのフォントサイズ

def parse_final_decomp(path: Path, label: str) -> pd.DataFrame:
    """
    FINAL_DECOMP_MMPBSA_*.dat をパースして DataFrame を返す。
    列: Residue, [Internal|vdW|Electrostatic|Polar|NonPolar|TOTAL] × (Avg, SD, SEM), Compound
    """
    rows, in_table = [], False
    with path.open("r") as f:
        for line in f:
            if line.strip().startswith("Residue,Internal"):
                in_table = True
                continue
            if in_table:
                if (not line.strip()) or line.startswith("|") or line.strip().startswith("Total Energy"):
                    break
                parts = next(csv.reader([line], skipinitialspace=True))
                if len(parts) < 19:  # Residue + 6ブロック×(Avg, SD, SEM) = 19列
                    parts += [""] * (19 - len(parts))
                rows.append(parts[:19])

    cols = ["Residue"]
    blocks = ["Internal","vdW","Electrostatic","Polar","NonPolar","TOTAL"]
    metrics = ["Avg","SD","SEM"]
    for b in blocks:
        for m in metrics:
            cols.append(f"{b}_{m}")

    df = pd.DataFrame(rows, columns=cols)
    for c in cols[1:]:
        df[c] = pd.to_numeric(df[c], errors="coerce")
    df["Compound"] = label
    return df

def is_interest(res: str) -> bool:
    """リガンド(L:)は除外し、それ以外（タンパク質/金属/水など）は残す。"""
    return not res.startswith("L:")

def main():
    # 1) 読み込み
    bes = parse_final_decomp(FILE_BES, "BES")
    kkl = parse_final_decomp(FILE_KKL, "KKL35")

    # 2) リガンド除外
    bes_f = bes[bes["Residue"].apply(is_interest)].copy()
    kkl_f = kkl[kkl["Residue"].apply(is_interest)].copy()

    # 3) 残基で結合（BES と KKL35 の TOTAL_Avg を横並び）
    merged = pd.merge(
        bes_f[["Residue","TOTAL_Avg"]],
        kkl_f[["Residue","TOTAL_Avg"]],
        on="Residue", how="outer", suffixes=("_BES","_KKL35")
    )

    # 4) フィルタ条件: どちらか一方で ΔG ≤ -0.5
    mask = (merged["TOTAL_Avg_BES"] <= NEG_THRESHOLD) | (merged["TOTAL_Avg_KKL35"] <= NEG_THRESHOLD)
    filtered = merged[mask].copy()

    # 5) 寄与の強さ = max(|BES|, |KKL35|)
    filtered["strength"] = filtered[["TOTAL_Avg_BES","TOTAL_Avg_KKL35"]].abs().max(axis=1)

    # 6) 上位 TOP_N を抽出（強い順）
    sorted_df = filtered.sort_values("strength", ascending=False)
    top = sorted_df if (TOP_N is None) else sorted_df.head(TOP_N)

    # 7) CSV 出力
    top_out = top[["Residue","TOTAL_Avg_BES","TOTAL_Avg_KKL35","strength"]].reset_index(drop=True)
    top_out.to_csv(OUT_CSV, index=False)

    # 8) プロット（横棒、BES=blue, KKL35=orange、数値ラベル2桁）
    fig, ax = plt.subplots(figsize=(18, max(8, 0.7*len(top) + 4)))
    y_pos = np.arange(len(top))
    ax.barh(y_pos - BAR_H/2, top["TOTAL_Avg_BES"],   height=BAR_H, color="tab:blue",   label="BES",   linewidth=0, edgecolor="none")
    ax.barh(y_pos + BAR_H/2, top["TOTAL_Avg_KKL35"], height=BAR_H, color="tab:orange", label="KKL-35", linewidth=0, edgecolor="none")
    # 凡例を右上（右端）に配置し、フォントサイズを大きめに
    ax.legend(loc="upper right", bbox_to_anchor=(1.0, 1.0), fontsize=32)

    # 軸周りのフォントサイズ拡張
    ax.tick_params(labelsize=20)  # Y軸のアミノ酸ラベルを大きく
    ax.xaxis.label.set_size(18)
    ax.yaxis.label.set_size(18)

    for i, row in top.reset_index(drop=True).iterrows():
        bes_val = row["TOTAL_Avg_BES"]
        kkl_val = row["TOTAL_Avg_KKL35"]
        ax.text(bes_val + (0.1 if bes_val >= 0 else -0.1), y_pos[i]-BAR_H/2, f"{bes_val:.2f}",
                va="center", ha="left" if bes_val >= 0 else "right", fontsize=LABEL_FS)
        ax.text(kkl_val + (0.1 if kkl_val >= 0 else -0.1), y_pos[i]+BAR_H/2, f"{kkl_val:.2f}",
                va="center", ha="left" if kkl_val >= 0 else "right", fontsize=LABEL_FS)

    ax.set_yticks(y_pos)
    ax.set_yticklabels(top["Residue"].str.replace("^R::", "", regex=True).str.replace("^R:", "", regex=True).str.replace(r":(\d+)$", r"\1", regex=True))
    ax.set_xlabel("Per-residue ΔG (kcal/mol)")
    # ax.set_title("Top 20 residues with ΔG ≤ -0.5 kcal/mol in either compound\nRanked by max(|ΔG|); BES=blue, KKL35=orange")
    ax.axvline(0, color="black", lw=0.8)
    ax.legend(loc="upper right", fontsize=32)

    plt.tight_layout()
    plt.savefig(OUT_PNG, dpi=600, bbox_inches="tight", facecolor='white', edgecolor='none')
    plt.savefig(OUT_SVG, bbox_inches="tight", facecolor='white', edgecolor='none', 
                format='svg', metadata={'Creator': 'matplotlib', 'Title': 'Per-residue MMPBSA Analysis'})
    print(f"Saved figure (PNG): {OUT_PNG.resolve()}")
    print(f"Saved figure (SVG): {OUT_SVG.resolve()}")
    print(f"Saved data        : {OUT_CSV.resolve()}")

if __name__ == "__main__":
    main()
