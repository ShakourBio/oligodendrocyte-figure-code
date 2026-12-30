# Figure 4E/F signature analysis

Figure4EF_analysis.R computes scores and produces activity-decile UMAPs and standardized-score comparisons.
It starts from a processed Seurat object. The object must contain ACTIVITY counts and normalized data, a sample column with Ctrl and ESI1, and wnn.umap coordinates.

inputs/Age_Signatures.gmt supplies the Age, Stress/death, Myelination and Immune gene sets. Genes are matched case-insensitively.
Zsum uses gene-wise median/MAD scaling, mean/SD fallback and a +/-5 cap.
ActSum sums normalized activity; Breadth counts genes with nonzero activity counts. Scores are not divided by gene count.

Figure 4E uses joint rank-average activity deciles. Figure 4F uses two-sided asymptotic Wilcoxon tests without continuity correction, BH-adjusted across four Zsum signatures.
Cell-level tests are exploratory because there is one biological sample per condition.

Requirements: R with Seurat, Matrix, ggplot2 and patchwork. The output directory must be new and its parent must exist.

```r
source("Figure4EF_analysis.R")
run_figure4ef("path/to/processed.rds", "inputs/Age_Signatures.gmt", "path/to/new_output")
```

Outputs include cell scores, activity deciles, plots, F statistics, an RDS with scores and gene coverage, and session information. The RDS retains numeric precision.
