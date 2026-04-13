# Methods — RNA-seq Differential Expression

## Biological Background

Bulk RNA sequencing (RNA-seq) measures the transcriptome-wide abundance of
mRNA molecules.  Read counts for each gene in each sample are modelled
statistically to identify genes whose expression differs between conditions.

## Data Simulation

A count matrix of 5 000 genes × 6 samples was generated from a
**Negative Binomial** distribution (dispersion φ = 0.1), which is the
standard generative model for RNA-seq data (Love *et al.* DESeq2, 2014).
Roughly 10 % of genes carry a true signal:
* 5 % up-regulated in treatment (fold change 2–8×)
* 5 % down-regulated in treatment (fold change 0.125–0.5×)

## Normalisation

Library-size normalisation is performed by computing
**log₂(CPM + 1)** where CPM = counts per million mapped reads.
This removes inter-sample differences in sequencing depth.

## Differential Expression Testing

For each gene a **Welch t-test** (unequal variance) is applied to the
log-CPM values of the two groups.  This approximates the behaviour of
production tools (edgeR, DESeq2, limma-voom) while remaining dependency-free.

## Multiple Testing Correction

Raw p-values are adjusted using the **Benjamini-Hochberg** (BH) procedure
to control the False Discovery Rate (FDR) at 5 %.

## Thresholds

A gene is called differentially expressed if:
* **FDR < 0.05** AND
* **|log₂FC| > 1** (corresponding to a ≥ 2-fold change)

## References

* Love *et al.* (2014) DESeq2. *Genome Biology* 15:550.
* Robinson *et al.* (2010) edgeR. *Bioinformatics* 26:139-140.
* Ritchie *et al.* (2015) limma. *Nucleic Acids Res.* 43:e47.
* Benjamini & Hochberg (1995) FDR. *J. Royal Stat. Soc.* 57:289-300.
