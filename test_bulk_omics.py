#!/usr/bin/env python3
"""
Bulk 组学数据测试脚本
=====================
模拟 bulk RNA-seq 表达矩阵，进行基本的差异分析、PCA、热图和火山图。
用于测试 Python 环境是否具备跑组学数据的能力。

依赖: numpy, pandas, scipy, matplotlib, seaborn, scikit-learn
"""

import warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
import matplotlib
matplotlib.use("Agg")  # 无 GUI 后端，纯文件输出
import matplotlib.pyplot as plt
import seaborn as sns

# ============================================================
# 1. 模拟 bulk RNA-seq 表达矩阵
# ============================================================
print("=" * 60)
print("1. 生成模拟 bulk RNA-seq 表达矩阵")
print("=" * 60)

np.random.seed(42)

N_GENES = 500
N_SAMPLES = 12  # 6 对照 + 6 处理

gene_ids = [f"GENE_{i:04d}" for i in range(1, N_GENES + 1)]
sample_ids = [f"Control_{i+1}" for i in range(6)] + [f"Treatment_{i+1}" for i in range(6)]
group = np.array(["Control"] * 6 + ["Treatment"] * 6)

# 更真实的模拟：每个基因有基线表达 + 生物学噪声 + 处理效应
# 基因基线表达 (log2 scale)
baseline = np.random.normal(loc=5.0, scale=2.0, size=N_GENES)

# 生物学变异 (样本间差异)
bio_noise = np.random.normal(0, 0.5, size=(N_GENES, N_SAMPLES))

# 构建表达矩阵：基线 + 生物噪声
expr_matrix = baseline[:, np.newaxis] + bio_noise

# 随机使 10% 基因在 Treatment 组中差异表达
de_genes = np.random.choice(N_GENES, size=int(N_GENES * 0.1), replace=False)
is_de = np.zeros(N_GENES, dtype=bool)
is_de[de_genes] = True

# 添加处理效应 (Treatment 组加上 log2FC 1.5~3.5)
fold_changes = np.random.choice([-1, 1], size=len(de_genes)) * np.random.uniform(1.5, 3.5, size=len(de_genes))
for i, g in enumerate(de_genes):
    expr_matrix[g, 6:] += fold_changes[i]

# 确保非负
expr_matrix = np.maximum(expr_matrix, 0)

# 构建 DataFrame
df = pd.DataFrame(expr_matrix, index=gene_ids, columns=sample_ids)
df.index.name = "Gene"
df.columns.name = "Sample"

print(f"  基因数: {df.shape[0]}")
print(f"  样本数: {df.shape[1]}")
print(f"  分组: Control={sum(group=='Control')}, Treatment={sum(group=='Treatment')}")
print(f"  差异表达基因数(预设): {len(de_genes)}")
print()

# ============================================================
# 2. 数据预处理：过滤低表达基因 & 标准化
# ============================================================
print("=" * 60)
print("2. 数据预处理")
print("=" * 60)

# 过滤：至少在一半样本中表达 > 0.5
keep = (df > 0.5).sum(axis=1) >= (N_SAMPLES // 2)
df_filtered = df.loc[keep].copy()
print(f"  过滤后基因数: {df_filtered.shape[0]} (移除 {sum(~keep)} 个低表达基因)")

# Z-score 标准化（按基因）
scaler = StandardScaler()
df_scaled = pd.DataFrame(
    scaler.fit_transform(df_filtered.T).T,
    index=df_filtered.index,
    columns=df_filtered.columns,
)
print("  完成 Z-score 标准化 (按基因)")
print()

# ============================================================
# 3. 差异表达分析 (Welch's t-test)
# ============================================================
print("=" * 60)
print("3. 差异表达分析 (Welch's t-test)")
print("=" * 60)

ctrl_cols = [c for c in df_filtered.columns if c.startswith("Control")]
treat_cols = [c for c in df_filtered.columns if c.startswith("Treatment")]


def run_de_analysis(expr_df):
    """对每个基因做 Welch's t-test"""
    results = []
    for gene in expr_df.index:
        ctrl_vals = expr_df.loc[gene, ctrl_cols].values.astype(float)
        treat_vals = expr_df.loc[gene, treat_cols].values.astype(float)
        t_stat, p_val = stats.ttest_ind(treat_vals, ctrl_vals, equal_var=False)
        log2fc = np.mean(treat_vals) - np.mean(ctrl_vals)
        results.append(
            {
                "gene": gene,
                "log2FC": log2fc,
                "t_statistic": t_stat,
                "pvalue": p_val,
                "mean_control": np.mean(ctrl_vals),
                "mean_treatment": np.mean(treat_vals),
            }
        )
    return pd.DataFrame(results)


de_results = run_de_analysis(df_filtered)

# 多重检验校正 (Benjamini-Hochberg)
from scipy.stats import false_discovery_control as fdr_bh

pvals = de_results["pvalue"].values
# 处理 NaN
pvals_clean = np.where(np.isnan(pvals), 1.0, pvals)
de_results["padj"] = fdr_bh(pvals_clean)
de_results["-log10(padj)"] = -np.log10(de_results["padj"].values.clip(min=1e-300))

# 标记显著性
de_results["significant"] = (de_results["padj"] < 0.05) & (abs(de_results["log2FC"]) > 0.5)
sig_genes = de_results[de_results["significant"]]

print(f"  显著差异表达基因数 (padj<0.05 & |log2FC|>0.5): {len(sig_genes)}")
print(f"  上调: {sum(sig_genes['log2FC'] > 0)}")
print(f"  下调: {sum(sig_genes['log2FC'] < 0)}")
print()

# ============================================================
# 4. PCA 降维
# ============================================================
print("=" * 60)
print("4. PCA 降维分析")
print("=" * 60)

pca = PCA(n_components=2)
pca_result = pca.fit_transform(df_scaled.T)
pca_df = pd.DataFrame(pca_result, index=df_scaled.columns, columns=["PC1", "PC2"])
pca_df["Group"] = group
pca_df["Label"] = df_scaled.columns

print(f"  PC1 解释方差比: {pca.explained_variance_ratio_[0]:.3f}")
print(f"  PC2 解释方差比: {pca.explained_variance_ratio_[1]:.3f}")
print()

# ============================================================
# 5. 可视化
# ============================================================
print("=" * 60)
print("5. 生成图片")
print("=" * 60)

color_palette = {"Control": "#4C72B0", "Treatment": "#C44E52"}
output_prefix = "bulk_omics_test"

# -------- 图 A: PCA --------
fig, axes = plt.subplots(2, 3, figsize=(18, 12))

ax = axes[0, 0]
for grp in ["Control", "Treatment"]:
    subset = pca_df[pca_df["Group"] == grp]
    ax.scatter(
        subset["PC1"], subset["PC2"],
        c=color_palette[grp], label=grp, s=100, edgecolors="k", alpha=0.85
    )
    for _, row in subset.iterrows():
        ax.annotate(row["Label"], (row["PC1"], row["PC2"]),
                     textcoords="offset points", xytext=(5, 5), fontsize=7)
ax.set_xlabel(f"PC1 ({pca.explained_variance_ratio_[0]:.1%})")
ax.set_ylabel(f"PC2 ({pca.explained_variance_ratio_[1]:.1%})")
ax.set_title("PCA Plot")
ax.legend()
ax.grid(True, alpha=0.3)

# -------- 图 B: 火山图 --------
ax = axes[0, 1]
de_results["color"] = "ns"
de_results.loc[(de_results["padj"] < 0.05) & (de_results["log2FC"] > 0.5), "color"] = "Up"
de_results.loc[(de_results["padj"] < 0.05) & (de_results["log2FC"] < -0.5), "color"] = "Down"

for c, label, s in [("ns", "NS", 3), ("Up", "Up", 15), ("Down", "Down", 15)]:
    subset = de_results[de_results["color"] == c]
    ax.scatter(subset["log2FC"], subset["-log10(padj)"],
               c={"ns": "grey", "Up": "#C44E52", "Down": "#4C72B0"}[c],
               label=f"{label} ({len(subset)})", s=s, alpha=0.6, edgecolors="none")

ax.axhline(-np.log10(0.05), color="red", linestyle="--", alpha=0.5, label="padj=0.05")
ax.axvline(0.5, color="blue", linestyle="--", alpha=0.3)
ax.axvline(-0.5, color="blue", linestyle="--", alpha=0.3)
ax.set_xlabel("log2 Fold Change")
ax.set_ylabel("-log10(adjusted p-value)")
ax.set_title(f"Volcano Plot\n({len(sig_genes)} DEGs)")
ax.legend(fontsize=7)

# -------- 图 C: Top DEGs 热图 --------
ax = axes[0, 2]
top_degs = de_results.nsmallest(50, "pvalue")["gene"].tolist()
heatmap_data = df_scaled.loc[top_degs]
sns.heatmap(
    heatmap_data, cmap="RdBu_r", center=0,
    xticklabels=True, yticklabels=False,
    ax=ax, cbar_kws={"label": "Z-score"}
)
ax.set_title(f"Top 50 DEGs Heatmap")
ax.set_xticklabels(ax.get_xticklabels(), rotation=45, ha="right", fontsize=7)

# -------- 图 D: p-value 分布直方图 --------
ax = axes[1, 0]
ax.hist(pvals_clean, bins=50, color="steelblue", edgecolor="white", alpha=0.8)
ax.axvline(0.05, color="red", linestyle="--", label="p=0.05")
ax.set_xlabel("p-value")
ax.set_ylabel("Frequency")
ax.set_title("P-value Distribution")
ax.legend()

# -------- 图 E: 表达量箱线图 (top DEG) --------
ax = axes[1, 1]
top_gene = sig_genes.nsmallest(1, "pvalue")["gene"].values[0] if len(sig_genes) > 0 else top_degs[0]
box_data = pd.DataFrame({
    "Expression": df_filtered.loc[top_gene].values,
    "Group": group,
})
sns.boxplot(data=box_data, x="Group", y="Expression", palette=color_palette, ax=ax)
sns.stripplot(data=box_data, x="Group", y="Expression", color="black", alpha=0.5, ax=ax)
ax.set_title(f"Top DEG: {top_gene}\npadj={de_results[de_results['gene']==top_gene]['padj'].values[0]:.2e}")

# -------- 图 F: MA Plot --------
ax = axes[1, 2]
de_results["baseMean"] = (de_results["mean_control"] + de_results["mean_treatment"]) / 2
ax.scatter(
    de_results["baseMean"], de_results["log2FC"],
    c=de_results["color"].map({"ns": "grey", "Up": "#C44E52", "Down": "#4C72B0"}),
    s=5, alpha=0.5, edgecolors="none"
)
ax.axhline(0, color="blue", linestyle="--", alpha=0.5)
ax.set_xlabel("Mean Expression (log2)")
ax.set_ylabel("log2 Fold Change")
ax.set_xscale("log")
ax.set_title("MA Plot")

plt.tight_layout()
fig.savefig(f"{output_prefix}_results.png", dpi=150, bbox_inches="tight")
print(f"  -> 已保存: {output_prefix}_results.png")

# -------- 图 G: 样本相关性热图（单独图，更清晰）-------
fig2, ax2 = plt.subplots(figsize=(10, 8))
corr_matrix = df_filtered.corr(method="spearman")
sns.heatmap(
    corr_matrix, cmap="RdBu_r", center=0.5, vmin=0, vmax=1,
    annot=True, fmt=".2f", linewidths=0.5,
    ax=ax2, cbar_kws={"label": "Spearman Correlation"}
)
ax2.set_title("Sample-Sample Spearman Correlation")
plt.tight_layout()
fig2.savefig(f"{output_prefix}_correlation.png", dpi=150, bbox_inches="tight")
print(f"  -> 已保存: {output_prefix}_correlation.png")

plt.close("all")
print()

# ============================================================
# 6. 导出结果
# ============================================================
print("=" * 60)
print("6. 导出结果表")
print("=" * 60)

de_out = de_results.drop(columns=["color"]).sort_values("pvalue")
de_out.to_csv(f"{output_prefix}_DE_results.csv", index=False)
print(f"  -> 已保存: {output_prefix}_DE_results.csv (全部基因差异分析结果)")

sig_out = de_out[de_out["significant"]].sort_values("padj")
sig_out.to_csv(f"{output_prefix}_significant_DEGs.csv", index=False)
print(f"  -> 已保存: {output_prefix}_significant_DEGs.csv ({len(sig_out)} 个显著 DEG)")

expr_out = df_filtered.copy()
expr_out.to_csv(f"{output_prefix}_expression_matrix.csv")
print(f"  -> 已保存: {output_prefix}_expression_matrix.csv (过滤后表达矩阵)")

# ============================================================
# 7. 环境信息
# ============================================================
print()
print("=" * 60)
print("7. Python 环境信息")
print("=" * 60)

import sys
import platform

print(f"  Python 版本: {sys.version}")
print(f"  平台: {platform.platform()}")

packages = ["numpy", "pandas", "scipy", "matplotlib", "seaborn", "sklearn"]
for pkg in packages:
    try:
        mod = __import__(pkg)
        ver = getattr(mod, "__version__", "?")
        print(f"  {pkg}: {ver}")
    except ImportError:
        print(f"  {pkg}: ❌ 未安装!")

print()
print("=" * 60)
print("✅ 测试完成! 如果你的环境能跑通说明可以处理组学数据。")
print("=" * 60)
