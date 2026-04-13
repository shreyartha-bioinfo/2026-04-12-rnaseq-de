#!/usr/bin/env python3
"""
pipeline.py — RNA-seq Differential Expression Pipeline
=======================================================

Steps
-----
1. Load raw count matrix
2. Filter low-count genes (at least 10 counts in ≥2 samples)
3. Normalise: log2(CPM + 1)   [log-CPM]
4. Exploratory PCA to confirm replicate grouping
5. Differential expression: Welch t-test on log-CPM values
   (approximates edgeR/limma for illustration purposes)
6. Multiple-testing correction: Benjamini-Hochberg FDR
7. Export results table
8. Plot: Volcano, MA, Heatmap
"""

import warnings
warnings.filterwarnings("ignore")

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")           # non-interactive backend (no display needed)
import matplotlib.pyplot as plt
import seaborn as sns
from scipy import stats
from sklearn.decomposition import PCA

# ── paths ──────────────────────────────────────────────────────────────
DATA_DIR    = Path("data")
RESULTS_DIR = Path("results")
RESULTS_DIR.mkdir(exist_ok=True)

# ══════════════════════════════════════════════════════════════════════
# 1. Load data
# ══════════════════════════════════════════════════════════════════════
print("Loading raw counts …")
counts = pd.read_csv(DATA_DIR / "raw_counts.csv", index_col="gene_id")
ctrl_cols  = [c for c in counts.columns if c.startswith("ctrl")]
treat_cols = [c for c in counts.columns if c.startswith("treat")]
print(f"  {counts.shape[0]} genes, {counts.shape[1]} samples")

# ══════════════════════════════════════════════════════════════════════
# 2. Filter low-count genes
# ══════════════════════════════════════════════════════════════════════
MIN_COUNTS = 10
MIN_SAMPLES = 2
keep = (counts >= MIN_COUNTS).sum(axis=1) >= MIN_SAMPLES
counts = counts.loc[keep]
print(f"  After filtering: {counts.shape[0]} genes retained")

# ══════════════════════════════════════════════════════════════════════
# 3. Normalise: log2(CPM + 1)
# ══════════════════════════════════════════════════════════════════════
lib_sizes = counts.sum(axis=0)         # total mapped reads per sample
cpm       = counts.div(lib_sizes) * 1e6
log_cpm   = np.log2(cpm + 1)
log_cpm.to_csv(RESULTS_DIR / "counts_normalised.csv")
print("  Saved results/counts_normalised.csv")

# ══════════════════════════════════════════════════════════════════════
# 4. PCA — visualise replicate clustering
# ══════════════════════════════════════════════════════════════════════
print("Running PCA …")
pca    = PCA(n_components=2)
coords = pca.fit_transform(log_cpm.T)   # samples as rows
var_ex = pca.explained_variance_ratio_ * 100

fig, ax = plt.subplots(figsize=(5, 5))
colors  = ["steelblue"] * len(ctrl_cols) + ["tomato"] * len(treat_cols)
labels  = ctrl_cols + treat_cols
for (x, y), col, lab in zip(coords, colors, labels):
    ax.scatter(x, y, c=col, s=80, zorder=3)
    ax.text(x + 0.03, y + 0.03, lab, fontsize=8)
ax.set_xlabel(f"PC1 ({var_ex[0]:.1f} %)")
ax.set_ylabel(f"PC2 ({var_ex[1]:.1f} %)")
ax.set_title("PCA of log-CPM normalised counts")
from matplotlib.patches import Patch
ax.legend(handles=[Patch(color="steelblue", label="Control"),
                    Patch(color="tomato",   label="Treatment")])
plt.tight_layout()
plt.savefig(RESULTS_DIR / "pca_plot.png", dpi=150)
plt.close()

# ══════════════════════════════════════════════════════════════════════
# 5. Differential expression — Welch t-test per gene
# ══════════════════════════════════════════════════════════════════════
print("Running differential expression tests …")
results = []
ctrl_mat  = log_cpm[ctrl_cols].values
treat_mat = log_cpm[treat_cols].values

for i, gene in enumerate(log_cpm.index):
    ctrl_vals  = ctrl_mat[i]
    treat_vals = treat_mat[i]
    # Welch t-test (unequal variances)
    t_stat, p_val = stats.ttest_ind(treat_vals, ctrl_vals, equal_var=False)
    log2fc = treat_vals.mean() - ctrl_vals.mean()   # in log2 space → already log2FC
    mean_expr = (ctrl_vals.mean() + treat_vals.mean()) / 2
    results.append({
        "gene_id":   gene,
        "log2FC":    round(log2fc,   4),
        "mean_expr": round(mean_expr, 4),
        "t_stat":    round(t_stat,   4),
        "pvalue":    p_val,
    })

de_df = pd.DataFrame(results).set_index("gene_id")

# ══════════════════════════════════════════════════════════════════════
# 6. Multiple-testing correction — Benjamini-Hochberg FDR
# ══════════════════════════════════════════════════════════════════════
def bh_correction(p_values: np.ndarray) -> np.ndarray:
    """
    Benjamini-Hochberg procedure for controlling the False Discovery Rate.
    Returns adjusted p-values (q-values).
    """
    n   = len(p_values)
    order = np.argsort(p_values)
    ranks = np.empty(n, dtype=int)
    ranks[order] = np.arange(1, n + 1)
    adj = p_values * n / ranks
    # enforce monotonicity (min-cumulative from right)
    adj_sorted = adj[order]
    for i in range(n - 2, -1, -1):
        adj_sorted[i] = min(adj_sorted[i], adj_sorted[i + 1])
    adj[order] = adj_sorted
    return np.clip(adj, 0, 1)

de_df["FDR"] = bh_correction(de_df["pvalue"].values)

# Classify genes
de_df["status"] = "not_significant"
de_df.loc[(de_df["FDR"] < 0.05) & (de_df["log2FC"] >  1), "status"] = "up"
de_df.loc[(de_df["FDR"] < 0.05) & (de_df["log2FC"] < -1), "status"] = "down"

de_df = de_df.sort_values("FDR")
de_df.to_csv(RESULTS_DIR / "de_results.csv")

n_up   = (de_df["status"] == "up").sum()
n_down = (de_df["status"] == "down").sum()
print(f"  DEGs: {n_up} up-regulated, {n_down} down-regulated (FDR<0.05, |log2FC|>1)")

# ══════════════════════════════════════════════════════════════════════
# 7a. Volcano plot
# ══════════════════════════════════════════════════════════════════════
print("Plotting volcano …")
palette = {"up": "tomato", "down": "steelblue", "not_significant": "lightgrey"}
fig, ax = plt.subplots(figsize=(7, 6))
for status, grp in de_df.groupby("status"):
    ax.scatter(grp["log2FC"], -np.log10(grp["FDR"] + 1e-300),
               c=palette[status], s=8, alpha=0.6, label=status, rasterized=True)
ax.axhline(-np.log10(0.05), ls="--", lw=0.8, color="black")
ax.axvline(-1, ls="--", lw=0.8, color="black")
ax.axvline( 1, ls="--", lw=0.8, color="black")
ax.set_xlabel("log₂ Fold Change (Treated / Control)")
ax.set_ylabel("-log₁₀(FDR)")
ax.set_title("Volcano Plot — RNA-seq DE Results")
ax.legend(markerscale=2, fontsize=9)
plt.tight_layout()
plt.savefig(RESULTS_DIR / "volcano_plot.png", dpi=150)
plt.close()

# ══════════════════════════════════════════════════════════════════════
# 7b. MA plot (mean expression vs log2FC)
# ══════════════════════════════════════════════════════════════════════
print("Plotting MA plot …")
fig, ax = plt.subplots(figsize=(7, 5))
for status, grp in de_df.groupby("status"):
    ax.scatter(grp["mean_expr"], grp["log2FC"],
               c=palette[status], s=8, alpha=0.6, label=status, rasterized=True)
ax.axhline(0, color="black", lw=0.8)
ax.set_xlabel("Average log₂-CPM Expression")
ax.set_ylabel("log₂ Fold Change")
ax.set_title("MA Plot — RNA-seq DE Results")
ax.legend(markerscale=2, fontsize=9)
plt.tight_layout()
plt.savefig(RESULTS_DIR / "ma_plot.png", dpi=150)
plt.close()

# ══════════════════════════════════════════════════════════════════════
# 7c. Heatmap of top 50 DEGs
# ══════════════════════════════════════════════════════════════════════
print("Plotting heatmap …")
top50 = de_df[de_df["status"] != "not_significant"].head(50).index
if len(top50) > 0:
    hm_data = log_cpm.loc[top50]
    # Z-score per gene for cleaner visualisation
    hm_z = hm_data.sub(hm_data.mean(axis=1), axis=0).div(
        hm_data.std(axis=1).replace(0, 1), axis=0
    )
    col_colors = (["steelblue"] * len(ctrl_cols) + ["tomato"] * len(treat_cols))
    g = sns.clustermap(
        hm_z,
        cmap="RdBu_r",
        col_colors=col_colors,
        yticklabels=True,
        figsize=(8, max(6, len(top50) * 0.22)),
        dendrogram_ratio=0.1,
    )
    g.fig.suptitle("Top 50 DEGs — Z-scored log-CPM", y=1.02)
    g.savefig(RESULTS_DIR / "heatmap_top50.png", dpi=150, bbox_inches="tight")
    plt.close("all")

print("\n=== Pipeline complete ===")
print(f"Results written to: results/")
print(de_df[de_df["status"] != "not_significant"][["log2FC", "FDR", "status"]].head(10).to_string())
