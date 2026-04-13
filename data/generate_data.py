#!/usr/bin/env python3
"""
generate_data.py — Synthetic RNA-seq count matrix
==================================================
Creates a CSV count matrix that mimics the output of a read-counting
tool like featureCounts or HTSeq.

Biological model
----------------
* 5 000 genes, 6 samples (3 control + 3 treated)
* Read counts are drawn from a Negative Binomial distribution,
  which captures the over-dispersion seen in real RNA-seq data.
* Roughly 10 % of genes are "truly" differentially expressed:
  - 5 % up-regulated in treatment  (fold change 2–8×)
  - 5 % down-regulated in treatment (fold change 1/8 – 1/2×)
"""

import numpy as np
import pandas as pd

SEED      = 42
N_GENES   = 5_000
N_CTRL    = 3          # replicates per condition
N_TREAT   = 3
DISP      = 0.1        # NB dispersion parameter (phi); higher = more variance

rng = np.random.default_rng(SEED)

# --- baseline mean expression (log-normal, mimics real count distributions)
base_means = rng.lognormal(mean=4.5, sigma=1.5, size=N_GENES).astype(float)

# --- assign true DE status for 10 % of genes
de_idx_up   = rng.choice(N_GENES, size=N_GENES // 20, replace=False)
de_idx_down = rng.choice(
    list(set(range(N_GENES)) - set(de_idx_up)),
    size=N_GENES // 20, replace=False,
)

treat_means = base_means.copy()
treat_means[de_idx_up]   *= rng.uniform(2, 8,   size=len(de_idx_up))
treat_means[de_idx_down] *= rng.uniform(0.125, 0.5, size=len(de_idx_down))

def nb_sample(means: np.ndarray, n_samples: int, dispersion: float) -> np.ndarray:
    """
    Draw samples from a Negative Binomial parameterised by mean (mu) and
    dispersion (phi) where Var = mu + phi * mu^2.
    scipy uses (r, p) parameterisation:
        r = 1 / phi
        p = r / (r + mu)
    """
    r = 1.0 / dispersion
    rows = []
    for mu in means:
        p = r / (r + mu)
        counts = rng.negative_binomial(r, p, size=n_samples)
        rows.append(counts)
    return np.array(rows)   # shape (N_GENES, n_samples)

ctrl_counts  = nb_sample(base_means,  N_CTRL,  DISP)
treat_counts = nb_sample(treat_means, N_TREAT, DISP)

counts = np.hstack([ctrl_counts, treat_counts])

sample_names = (
    [f"ctrl_{i+1}"  for i in range(N_CTRL)] +
    [f"treat_{i+1}" for i in range(N_TREAT)]
)
gene_ids = [f"Gene_{i:05d}" for i in range(N_GENES)]

df = pd.DataFrame(counts, index=gene_ids, columns=sample_names)
df.index.name = "gene_id"

# save
df.to_csv("data/raw_counts.csv")
print(f"Saved data/raw_counts.csv  ({df.shape[0]} genes × {df.shape[1]} samples)")

# also save true DE labels for evaluation
labels = pd.Series("not_de", index=gene_ids, name="true_status")
labels.iloc[de_idx_up]   = "up"
labels.iloc[de_idx_down] = "down"
labels.to_csv("data/true_de_labels.csv", header=True)
print("Saved data/true_de_labels.csv")
