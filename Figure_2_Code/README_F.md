# Figure 2F: start here

To draw the saved layout, run from this folder with R installed:

    Rscript Figure2_F_saved_layout.R Reference_GA_Focused_Embedding.csv example_F.pdf

Choose a new output name; existing files are not overwritten.

Each row is one cell. The script checks IDs, coordinates and groups, then plots the saved UMAP1/UMAP2 pairs with equal axis scales.
It does not recalculate PCA, UMAP or scores. The legend shows Adult and Pediatric; source group IDs remain unchanged.
F_saved_layout_preview.pdf is the tested group preview (2,775 cells), not the manually edited panel.

Figure2_F_focused_UMAP.R is a separate fresh rerun; its coordinates differ from the saved layout.
Figure2_F_multiome_matrix_to_values.R computes adjusted scores and statistics. Details and provenance follow.

# Figure 2F: multiome workflow

Adapted from the later QC revision PedAdult_ATAC_DNQC_FragmentGA_FINAL_V2.R. This starts from saved FeatureMatrix counts and metadata; fragment counting and cell selection are not reconstructed. It is a pediatric/adult donor comparison, not a demonstrated ESI1-versus-control treatment test. 

## Run

    Rscript Figure2_F_multiome_matrix_to_values.R GA_Raw_Counts.rds Multiome_QC_meta.rds inputs/Multiome_Age_Signatures.csv results/F [object.rds]

Omit the optional object or replace [object.rds] with its path, without brackets. Counts are gene-by-cell sparse RDS. Metadata has matching cell IDs as row names and age_sample_group, nCount_ATAC, TSS.enrichment and nucleosome_signal. The signature CSV supplies four signature columns. Matrix and data.table are required; the optional object transfer also needs Seurat and Signac.

## Outputs and interpretation

The script scales saved counts to 10,000 by ATAC depth, applies log1p, fits the revision gene-wise group and QC model, and evaluates QC at median covariates. GA_DepthNorm.rds and GA_Adjusted_Genes.rds hold matrices; GA_AgeSignature_cell_scores.csv holds per-cell adjusted sums and means. GA_scores_long.csv contains AdjSum and AdjMean for four signatures. GA_statistics.csv reports the revision cell-level Wilcoxon (exact=FALSE), Welch test, Hedges g and BH-adjusted p-values. These tests treat cells as observations, not independent donors.

With the optional Seurat object, the script selects wnn.umap if present, otherwise the first UMAP reduction, and joins AdjMean scores by cell ID into GA_Existing_Embedding.csv. It rejects missing scored cells and reports the reduction used. This transfers precomputed coordinates; it does not generate the UMAP or reproduce manual figure styling.

## Environment

Tested: R 4.3.3, Matrix 1.6.5, data.table 1.17.0; optional object transfer: Seurat 5.2.1 and Signac 1.14.0.

## Focused GA UMAP rerun 

    Rscript Figure2_F_focused_UMAP.R results/F/GA_Adjusted_Genes.rds results/F_focused

This separate script reads the adjusted gene-by-cell RDS from the values workflow and requires R packages irlba and uwot. It writes GA_Focused_Embedding.csv (cell, UMAP1/2, PC1/2), GA_PCA_Genes.csv and GA_Focused_PCs.csv, and refuses to overwrite those names. It generates coordinates, not a plot or scores; join scores by cell ID if needed.

The script adapts `build_focused_embedding` from `PedAdult_ATAC_DNQC_FragmentGA_FINAL_V2.R` and adds an explicit seed before PCA. Its fresh coordinates differ from the saved focused layout and the precomputed WNN transfer.

## Saved focused geometry reference

Reference_GA_Focused_Embedding.csv is a byte-identical copy of Ped_vs_Adult_Multiome/ATAC_DNQC_FragmentGA/tab/GA_Focused_Embedding.csv. Join on cell; UMAP1 and UMAP2 are saved coordinates. This is distinct from the WNN transfer and the fresh rerun.

## Reference visualization code

Reference_F_UMAP_MeanSum.R is an unchanged copy of PedAdult_ATAC_DNQC_UMAP_MeanSum_FINAL.R from Ped_vs_Adult_Multiome/ATAC_DNQC_UMAP_MeanSum. It uses saved focused embeddings and scores rather than recomputing UMAP. Its GA focused RDS is the one compared with Reference_GA_Focused_Embedding.csv above.

The reference script reads the original RDS and other inputs, not the packaged CSV directly. It contains machine-specific paths and writes to its configured output directory; it is included for reference, not as a self-contained rerun. Review and adapt paths and inputs before use or upload. This copy has not been rerun here. Figure2_F_focused_UMAP.R remains the separate fresh-UMAP rerun.