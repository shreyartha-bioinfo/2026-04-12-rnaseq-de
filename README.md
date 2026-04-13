            # RNA-seq Differential Expression Analysis

            **Date:** 2026-04-12
            **Tags:** `transcriptomics` `differential-expression` `statistics` `RNA-seq`
            **Repo:** `2026-04-12-rnaseq-de`

            ---

            ## Problem Statement

            Bulk RNA sequencing is the gold standard for measuring genome-wide gene
expression. In this pipeline we simulate a two-condition experiment (e.g.
treated vs. control) with 3 biological replicates per group and 5 000 genes. We
apply log-CPM normalisation, fit a quasi-negative-binomial dispersion model, and
use a Wald-test-like approach (via scipy.stats) to identify differentially
expressed genes (DEGs). Results are visualised as a volcano plot, an MA plot,
and a heatmap of the top 50 DEGs.

            ---

            ## Project Structure

            ```
            2026-04-12-rnaseq-de/
            ├── data/
            │   └── generate_data.py   # Creates all synthetic input datasets
            ├── analysis/
            │   └── pipeline.py        # End-to-end analysis pipeline
            ├── results/               # Output files and figures (git-tracked)
            ├── docs/
            │   └── methods.md         # Detailed methods and biological context
            ├── requirements.txt
            └── README.md
            ```

            ---

            ## Quick Start

            ```bash
            # 1. Install dependencies
            pip install -r requirements.txt

            # 2. Generate synthetic input data
            python3 data/generate_data.py

            # 3. Run the full analysis pipeline
            python3 analysis/pipeline.py

            # 4. Inspect outputs
            ls results/
            ```

            ---

            ## Methods Summary

            See [`docs/methods.md`](docs/methods.md) for a full description of the
            biological background, data model, statistical methods, and interpretation
            guide.

            ---

            ## Results Overview

            After running the pipeline you will find the following in `results/`:

            | File | Description |
|------|-------------|
| `results/counts_normalised.csv` | Log-CPM normalised count matrix |
| `results/de_results.csv` | Full DE table (log2FC, p-value, FDR) |
| `results/volcano_plot.png` | Volcano plot (log2FC vs -log10 FDR) |
| `results/ma_plot.png` | MA plot (average expression vs log2FC) |
| `results/heatmap_top50.png` | Heatmap of the 50 most significant DEGs |


            ---

            ## Dependencies

            | Package | Purpose |
            |---------|---------|
            | `numpy` | Numerical arrays and linear algebra |
| `pandas` | Tabular data handling |
| `matplotlib` | Base plotting library |
| `seaborn` | Statistical visualisation |
| `scipy` | Statistical tests and signal processing |
| `scikit-learn` | Machine learning algorithms |

            ---

            *Pipeline generated automatically by the Daily Bioinformatics Pipeline Generator.*
