# Input: adjusted gene-by-cell RDS with unique row and column names.
# Output: three CSVs in a fresh directory; existing output names are protected.
# focused GA embedding; core extracted from PedAdult_ATAC_DNQC_FragmentGA_FINAL_V2.R
# Explicit seed before PCA is an adaptation. This rerun creates new coordinates.
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=2) stop("Usage: Rscript script.R ADJUSTED_GENES.rds OUTDIR")
adjusted_gene_matrix <- as.matrix(readRDS(args[1]))
if (is.null(rownames(adjusted_gene_matrix)) || is.null(colnames(adjusted_gene_matrix)) || anyDuplicated(rownames(adjusted_gene_matrix)) || anyDuplicated(colnames(adjusted_gene_matrix))) stop("Unique gene and cell names required")
output_folder <- args[2]
dir.create(output_folder, recursive=TRUE, showWarnings=FALSE)
paths <- file.path(output_folder,c("GA_Focused_Embedding.csv","GA_PCA_Genes.csv","GA_Focused_PCs.csv"))
if (any(file.exists(paths))) stop("Refusing to overwrite outputs")
source_name <- "GA"
MAX_PCA_GENES <- 750
N_PCS <- 30
UMAP_NEIGHBORS <- 30
UMAP_MIN_DIST <- 0.30
set.seed(123)
  # Rank adjusted genes by variance.
  gene_variance <- apply(
    adjusted_gene_matrix,
    1,
    stats::var
  )

  gene_variance <- gene_variance[
    is.finite(gene_variance) &
      gene_variance > 0
  ]

  selected_genes <- names(
    sort(
      gene_variance,
      decreasing = TRUE
    )
  )

  selected_genes <- head(
    selected_genes,
    min(
      MAX_PCA_GENES,
      length(selected_genes)
    )
  )

  if (length(selected_genes) < 20) {
    stop(
      "Too few variable genes for focused embedding: ",
      source_name
    )
  }

  cell_by_gene <- t(
    adjusted_gene_matrix[
      selected_genes,
      ,
      drop = FALSE
    ]
  )

  keep_cells <- apply(
    cell_by_gene,
    1,
    function(z) {
      all(is.finite(z))
    }
  )

  cell_by_gene <- cell_by_gene[
    keep_cells,
    ,
    drop = FALSE
  ]

  if (nrow(cell_by_gene) < 50) {
    stop(
      "Too few cells remain for focused embedding: ",
      source_name
    )
  }

  n_pcs_use <- min(
    N_PCS,
    nrow(cell_by_gene) - 1,
    ncol(cell_by_gene) - 1
  )

  if (n_pcs_use < 2) {
    stop(
      "Fewer than two usable PCs for focused embedding: ",
      source_name
    )
  }

  # Center and scale selected genes for PCA.
  pca_fit <- irlba::prcomp_irlba(
    cell_by_gene,
    n = n_pcs_use,
    center = TRUE,
    scale. = TRUE
  )

  pc_embeddings <- pca_fit$x[
    ,
    seq_len(n_pcs_use),
    drop = FALSE
  ]

  rownames(pc_embeddings) <- rownames(cell_by_gene)
  colnames(pc_embeddings) <- paste0(
    "PC",
    seq_len(n_pcs_use)
  )

  n_neighbors_use <- min(
    UMAP_NEIGHBORS,
    nrow(pc_embeddings) - 1
  )

  if (n_neighbors_use < 2) {
    stop(
      "Too few cells for UMAP neighbors: ",
      source_name
    )
  }

  set.seed(123)

  # Embed the PCs using the revision parameters.
  umap_embedding <- uwot::umap(
    X = pc_embeddings,
    n_neighbors = n_neighbors_use,
    n_components = 2,
    metric = "euclidean",
    min_dist = UMAP_MIN_DIST,
    spread = 1,
    init = "spectral",
    n_threads = 1,
    verbose = TRUE
  )

  rownames(umap_embedding) <- rownames(pc_embeddings)
  colnames(umap_embedding) <- c("UMAP1", "UMAP2")

# Write coordinates, selected genes and PCs; no plot is generated.
write.csv(data.frame(cell=rownames(umap_embedding), umap_embedding, pc_embeddings[,1:2,drop=FALSE], check.names=FALSE), paths[1], row.names=FALSE)
write.csv(data.frame(gene=selected_genes), paths[2], row.names=FALSE)
write.csv(data.frame(cell=rownames(pc_embeddings), pc_embeddings, check.names=FALSE), paths[3], row.names=FALSE)
