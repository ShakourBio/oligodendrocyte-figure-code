# Figure 4: panels C, E and F

The plotting scripts produce panels C, E and F from the included processed data. They use saved values and do not run upstream processing or scoring.

## Run
Use R 4.3.3 with ggplot2 and patchwork. In RStudio select this folder as the working directory (Session > Set Working Directory > Choose Directory).
Keep inputs/ alongside the scripts, then run in the R console:

    source("Figure4C_reconstructed_plots.R")
    source("Figure4EF_reconstructed_plots.R")

The scripts write plots and related files into this folder. Re-running overwrites files with the same names.

## Inputs and methods
C: Figure4C_reconstructed_data_from_major_scores.csv contains matched cell IDs, sample, WNN coordinates and MOG ACTIVITY and SCT values exported from major_scores.rds.
C uses rank-based deciles with ties sharing the minimum rank.

E/F: cells.csv.gz contains saved per-cell scores. Figure4EF_wnn_umap_from_major_scores.csv contains WNN coordinates from the same object.

Cell_bins.csv.gz contains joint decile assignments and Bin_key.csv contains their colors. F compares Zsum scores between Ctrl and ESI1 using two-sided Wilcoxon tests with BH correction across four signatures. The comparison is cell-level, with one sample per condition.

## Figure 4E/F analysis

`Figure4EF_analysis.R` computes scores and generates panels E and F from a processed Seurat object and a GMT file. See [Figure4EF_README.md](Figure4EF_README.md) for inputs, usage, outputs and scope.