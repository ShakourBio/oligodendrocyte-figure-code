# Figure 2 D/E/F: matrix-to-values analysis

For the saved Figure 2F layout, start with README_F.md and Figure2_F_saved_layout.R. The fresh UMAP rerun is separate.

Two separate analyses are provided: external Velmeshev scATAC (D/E) and the authors' pediatric/adult multiome (F). The two matrix-to-values scripts begin with existing matrices, not FASTQs; the F script also computes cell-level revision statistics and can transfer a precomputed UMAP; final figure styling is not reconstructed. For the separate D/E UMAP and statistics companion, see README_DE_UMAP.md. For F statistics and embedding details, see README_F.md. Original files were not modified.

The inputs/ folder contains the two small signature files used in the tests; matrices and cell metadata are not included. Replace the placeholder paths below with local inputs and run from this folder. Each script refuses to overwrite its named outputs.

## D/E - Velmeshev gene activity

Input: Velmeshev_geneActivity_OPC_Oligos_logCP10k.h5ad, with X containing natural-log1p(CP10k) gene activity and obs columns Age, Cell_Type, Individual and Sample. The code selects Oligos and OPC at 758d, 4yr, 6.5yr, 8yr, 10yr, 25yr and 40yr, sums matched Age_Signature genes per cell, and averages cell sums within donor and lineage.

    python Figure2_DE_Velmeshev_matrix_to_values.py --matrix MATRIX.h5ad --gmt inputs/Age_Signatures.gmt --out results/DE

Outputs: velmeshev_age_cell_actsum.csv, velmeshev_age_donor_actsum.csv and velmeshev_age_gene_coverage.csv. Gene matching is case-insensitive; coverage records present genes.

Source: `New_Velmesh.ipynb` execution cells [6] (selection) and [4] (ActSum).

## F - authors' multiome

Inputs: saved FeatureMatrix gene-by-cell sparse counts (GA_Raw_Counts.rds), and metadata RDS with cell IDs as row names and age_sample_group, nCount_ATAC, TSS.enrichment and nucleosome_signal columns. The tested metadata was extracted from the revision's obj_5B_v3.rds and aligned to count columns. nCount_ATAC is per-cell ATAC depth, not a column sum of the signature-only matrix. The tested groups are Adult_ESI1 and Pediatric_donor2: an age-donor comparison, not a demonstrated ESI1-versus-control treatment comparison.

    Rscript Figure2_F_multiome_matrix_to_values.R GA_Raw_Counts.rds Multiome_QC_meta.rds inputs/Multiome_Age_Signatures.csv results/F

The script scales counts by 10000/nCount_ATAC, applies log1p, and fits gene-wise group and QC covariates. It evaluates QC at median TSS enrichment and nucleosome signal while retaining group effects and residuals, then sums and averages matched adjusted gene values per cell. Outputs are GA_DepthNorm.rds, GA_Adjusted_Genes.rds and GA_AgeSignature_cell_scores.csv (cell, n_genes, AdjSum, AdjMean). These scores are QC-adjusted, not simply unadjusted activity sums.

Source: PedAdult_ATAC_DNQC_FragmentGA_FINAL_V2.R and a later QC/sensitivity revision. This workflow starts from saved counts and selected cells.

## Tested environment

Python 3.8.8, anndata 0.9.2, numpy 1.24.3, pandas 2.0.3 and scipy 1.10.1 for D/E; R 4.3.3, Matrix 1.6.5 and data.table 1.17.0 for F; optional embedding transfer used Seurat 5.2.1 and Signac 1.14.0. These are tested versions, not a guarantee for other environments.

A separate focused GA UMAP rerun, Figure2_F_focused_UMAP.R, is described in README_F.md. It produces new coordinates rather than reproducing the saved layout.
