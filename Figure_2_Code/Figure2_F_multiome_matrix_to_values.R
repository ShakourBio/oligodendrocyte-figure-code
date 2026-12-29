# Figure 2F: pediatric/adult multiome gene activity
# Adapted from PedAdult_ATAC_DNQC_FragmentGA_FINAL_V2.R (QC revision).
# Usage: Rscript Figure2_F_multiome_matrix_to_values.R counts.rds metadata.rds signatures.csv output_dir [object.rds]
# Counts: saved FeatureMatrix gene-by-cell sparse matrix. Metadata: matching IDs,
# age_sample_group, nCount_ATAC, TSS.enrichment and nucleosome_signal.
# This is an age-donor comparison, not an ESI1-control treatment test.
# Matrix and data.table are required; optional object transfer needs Seurat and Signac.
# Four signature scores and cell-level revision statistics are calculated.
# Tests treat cells as observations, not independent donors. See README for limits.
# Optional object reuses stored UMAP coordinates; it does not compute the UMAP.
# Starts from saved counts and selected cells.

suppressPackageStartupMessages(library(Matrix))

# Fit each gene on age group and QC covariates. Evaluate QC at their medians
# while retaining the group term and fitted residuals, as in the source revision.
adjust_depth_norm_qc <- function(
  gene_matrix,
  meta_model
) {
  common_cells <- intersect(
    colnames(gene_matrix),
    rownames(meta_model)
  )

  gene_matrix <- gene_matrix[
    ,
    common_cells,
    drop = FALSE
  ]

  model_data <- meta_model[
    common_cells,
    ,
    drop = FALSE
  ]

  keep_gene <- apply(
    gene_matrix,
    1,
    function(z) {
      all(is.finite(z)) &&
        stats::sd(z) > 0
    }
  )

  gene_matrix <- gene_matrix[
    keep_gene,
    ,
    drop = FALSE
  ]

  if (nrow(gene_matrix) < 10) {
    stop("Too few nonconstant genes remain for depth_norm + QC adjustment.")
  }

  model_formula <- ~ age_sample_group +
    TSS.enrichment +
    nucleosome_signal

  design_matrix <- model.matrix(
    model_formula,
    data = model_data
  )

  if (qr(design_matrix)$rank < ncol(design_matrix)) {
    stop(
      "The depth_norm + QC design matrix is rank deficient. ",
      "Inspect group, TSS.enrichment, and nucleosome_signal."
    )
  }

  response_matrix <- t(gene_matrix)

  fit <- lm.fit(
    x = design_matrix,
    y = response_matrix
  )

  coefficient_matrix <- fit$coefficients

  rownames(coefficient_matrix) <- colnames(design_matrix)
  colnames(coefficient_matrix) <- colnames(response_matrix)

  reference_data <- model_data

  reference_data$TSS.enrichment <- median(
    model_data$TSS.enrichment,
    na.rm = TRUE
  )

  reference_data$nucleosome_signal <- median(
    model_data$nucleosome_signal,
    na.rm = TRUE
  )

  reference_design <- model.matrix(
    model_formula,
    data = reference_data
  )

  adjusted_cells_by_genes <- fit$residuals +
    reference_design %*% coefficient_matrix

  adjusted_gene_matrix <- t(adjusted_cells_by_genes)

  rownames(adjusted_gene_matrix) <- colnames(response_matrix)
  colnames(adjusted_gene_matrix) <- rownames(response_matrix)

  list(
    adjusted_gene_matrix = adjusted_gene_matrix,
    metadata = model_data,
    model_formula = model_formula
  )
}

# Configure input paths and a new destination; no existing outputs are replaced.
args <- commandArgs(trailingOnly = TRUE)
if (!(length(args) %in% c(4,5))) stop('Expected counts, metadata, signatures CSV, output directory')
out_dir <- args[4]
if (length(args)==5 && file.exists(file.path(out_dir,"GA_Existing_Embedding.csv"))) stop("Embedding output exists")
paths <- file.path(out_dir, c('GA_DepthNorm.rds', 'GA_Adjusted_Genes.rds', 'GA_AgeSignature_cell_scores.csv'))
if (any(file.exists(paths))) stop('Output already exists; choose a new directory')
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
if (!dir.exists(out_dir)) stop('Cannot create output directory')

# 1. Load the saved counts and matching per-cell metadata.
counts <- readRDS(args[1])
metadata <- readRDS(args[2])
stopifnot(inherits(counts, "sparseMatrix"), !is.null(colnames(counts)), !is.null(rownames(metadata)))
stopifnot(!anyDuplicated(colnames(counts)), !anyDuplicated(rownames(metadata)), all(colnames(counts) %in% rownames(metadata)))
metadata <- metadata[colnames(counts), , drop = FALSE]
depth <- as.numeric(metadata$nCount_ATAC)
if (any(!is.finite(depth)) || any(depth <= 0)) stop("Invalid ATAC depth")

# Scale each cell by 10,000 / nCount_ATAC, then log1p.
norm <- counts %*% Matrix::Diagonal(x = 10000 / depth)
norm@x <- log1p(norm@x)
norm <- as.matrix(norm)
storage.mode(norm) <- "double"
rownames(norm) <- rownames(counts)
colnames(norm) <- colnames(counts)

# Preserve the revision's adult reference level and remove incomplete covariates.
model <- data.frame(age_sample_group = factor(metadata$age_sample_group, levels = c("Adult_ESI1", "Pediatric_donor2")), TSS.enrichment = as.numeric(metadata$TSS.enrichment), nucleosome_signal = as.numeric(metadata$nucleosome_signal), row.names = rownames(metadata))
model <- model[complete.cases(model), , drop = FALSE]
result <- adjust_depth_norm_qc(norm, model)
saveRDS(norm, paths[1])
saveRDS(result$adjusted_gene_matrix, paths[2])
cat("Depth matrix:", dim(norm), "Adjusted matrix:", dim(result$adjusted_gene_matrix), "\n")

# 2. Sum and average the adjusted values for matched signature genes.
ga <- result$adjusted_gene_matrix
sig <- read.csv(args[3], check.names = FALSE, stringsAsFactors = FALSE)
if (!"Age_Signature" %in% names(sig)) stop("Age_Signature column missing")
if (is.null(rownames(ga)) || is.null(colnames(ga))) stop("Matrix needs gene and cell names")
genes <- trimws(as.character(sig[["Age_Signature"]]))
genes <- unique(genes[!is.na(genes) & genes != ""])
matched <- unique(rownames(ga)[toupper(rownames(ga)) %in% toupper(genes)])
if (!length(matched)) stop("No signature genes matched")
# The original sums and averages matched adjusted per-gene values for each cell.
values <- ga[matched, , drop = FALSE]
out <- data.frame(cell = colnames(ga), n_genes = length(matched), AdjSum = as.numeric(colSums(values)), AdjMean = as.numeric(colMeans(values)))
write.csv(out, paths[3], row.names = FALSE)
cat("Input genes:", length(genes), "matched:", length(matched), "cells:", ncol(ga), "\n")
# Revision score and statistics functions (PedAdult_ATAC_DNQC_FragmentGA_FINAL_V2.R)

library(data.table)
PED <- "Pediatric_donor2"
ADULT <- "Adult_ESI1"
PLOT_GROUP_LEVELS <- c(PED, ADULT)
SIG_ORDER <- c("Age_Signature","Age_Stress_Death","Age_Myelination","Age_Immune")
SOURCE_LABELS <- c(GA="Gene activity")
# Sum and average matching adjusted genes for each cell and signature.
make_signature_scores <- function(
  adjusted_gene_matrix,
  signatures,
  metadata,
  source_name
) {
  out <- rbindlist(
    lapply(
      names(signatures),
      function(signature_name) {
        available_gene_names <- rownames(adjusted_gene_matrix)

        matched_genes <- available_gene_names[
          toupper(available_gene_names) %in%
            toupper(signatures[[signature_name]])
        ]

        matched_genes <- unique(matched_genes)

        if (length(matched_genes) == 0) {
          return(NULL)
        }

        adjusted_sum <- colSums(
          adjusted_gene_matrix[
            matched_genes,
            ,
            drop = FALSE
          ]
        )

        adjusted_mean <- colMeans(
          adjusted_gene_matrix[
            matched_genes,
            ,
            drop = FALSE
          ]
        )

        data.table(
          cell = colnames(adjusted_gene_matrix),
          group = as.character(
            metadata[
              colnames(adjusted_gene_matrix),
              "age_sample_group"
            ]
          ),
          source = source_name,
          source_label = SOURCE_LABELS[[source_name]],
          signature = signature_name,
          n_genes = length(matched_genes),
          AdjSum = as.numeric(adjusted_sum),
          AdjMean = as.numeric(adjusted_mean)
        )
      }
    ),
    fill = TRUE
  )

  out[
    ,
    group := factor(
      group,
      levels = PLOT_GROUP_LEVELS
    )
  ]

  out[
    ,
    signature := factor(
      signature,
      levels = SIG_ORDER
    )
  ]

  out[]
}

# ==============================================================================
# 7. STATISTICS
# ==============================================================================

# Effect size helper: standardized group difference with small-sample correction.
hedges_g <- function(x, y) {
  x <- x[is.finite(x)]
  y <- y[is.finite(y)]

  nx <- length(x)
  ny <- length(y)

  if (nx < 2 || ny < 2) {
    return(NA_real_)
  }

  sx <- stats::sd(x)
  sy <- stats::sd(y)

  pooled_sd <- sqrt(
    (
      (nx - 1) * sx^2 +
        (ny - 1) * sy^2
    ) /
      (nx + ny - 2)
  )

  if (!is.finite(pooled_sd) || pooled_sd == 0) {
    return(NA_real_)
  }

  d <- (mean(x) - mean(y)) / pooled_sd
  correction <- 1 - 3 / (4 * (nx + ny) - 9)

  correction * d
}

# Compare pediatric and adult cell scores within source, signature and score type.
# Wilcoxon and Welch tests are cell-level; BH adjustment is grouped by source and score type.
calculate_statistics <- function(score_long) {
  stats <- score_long[
    ,
    {
      pediatric_values <- value[group == PED]
      adult_values <- value[group == ADULT]

      wilcoxon_p <- tryCatch(
        stats::wilcox.test(
          pediatric_values,
          adult_values,
          exact = FALSE
        )$p.value,
        error = function(e) {
          NA_real_
        }
      )

      welch_p <- tryCatch(
        stats::t.test(
          pediatric_values,
          adult_values,
          var.equal = FALSE
        )$p.value,
        error = function(e) {
          NA_real_
        }
      )

      list(
        n_pediatric_cells = length(pediatric_values),
        n_adult_cells = length(adult_values),
        pediatric_mean = mean(pediatric_values, na.rm = TRUE),
        adult_mean = mean(adult_values, na.rm = TRUE),
        pediatric_median = median(pediatric_values, na.rm = TRUE),
        adult_median = median(adult_values, na.rm = TRUE),
        pediatric_minus_adult = mean(
          pediatric_values,
          na.rm = TRUE
        ) - mean(
          adult_values,
          na.rm = TRUE
        ),
        hedges_g_pediatric_minus_adult = hedges_g(
          pediatric_values,
          adult_values
        ),
        wilcoxon_p = wilcoxon_p,
        welch_p = welch_p
      )
    },
    by = .(
      source,
      source_label,
      signature,
      score_type,
      n_genes
    )
  ]

  stats[
    ,
    wilcoxon_FDR := p.adjust(
      wilcoxon_p,
      method = "BH"
    ),
    by = .(
      source,
      score_type
    )
  ]

  stats[
    ,
    welch_FDR := p.adjust(
      welch_p,
      method = "BH"
    ),
    by = .(
      source,
      score_type
    )
  ]

  stats[
    ,
    higher_group := fifelse(
      pediatric_minus_adult > 0,
      PED,
      fifelse(
        pediatric_minus_adult < 0,
        ADULT,
        "Equal"
      )
    )
  ]

  stats[]
}
stopifnot(all(SIG_ORDER %in% names(sig)))
signatures <- lapply(sig[SIG_ORDER], function(x) {x <- trimws(as.character(x)); unique(x[!is.na(x) & nzchar(x)])})
extra_paths <- file.path(out_dir, c("GA_scores_long.csv","GA_statistics.csv"))
if (any(file.exists(extra_paths))) stop("Refusing to overwrite statistics outputs")
scores_wide <- make_signature_scores(ga, signatures, model, "GA")
scores_long <- melt(
  scores_wide,
  id.vars = c(
    "cell",
    "group",
    "source",
    "source_label",
    "signature",
    "n_genes"
  ),
  measure.vars = c(
    "AdjSum",
    "AdjMean"
  ),
  variable.name = "score_type",
  value.name = "value"
)

scores_long[
  ,
  group := factor(
    group,
    levels = PLOT_GROUP_LEVELS
  )
]

scores_long[
  ,
  signature := factor(
    signature,
    levels = SIG_ORDER
  )
]

statistics <- calculate_statistics(scores_long)
fwrite(scores_long, extra_paths[1])
fwrite(statistics, extra_paths[2])

# Transfer precomputed coordinates and join AdjMean scores by cell ID.
if (length(args)==5) {
  suppressPackageStartupMessages({library(Seurat); library(Signac)})
object <- readRDS(args[5])
scores <- copy(scores_long)
if (!all(c("cell","group","source","signature","score_type","value") %in% names(scores))) stop("Missing score columns")
scores <- scores[source=="GA" & score_type=="AdjMean"]
if (nrow(scores)==0 || anyDuplicated(scores[,.(cell,signature)])) stop("No scores or duplicate cell-signature rows")
reductions <- Reductions(object)
reduction_name <- if ("wnn.umap" %in% reductions) "wnn.umap" else { hits <- grep("umap",reductions,ignore.case=TRUE,value=TRUE); if (!length(hits)) stop("No UMAP in object"); hits[1] }
embedding <- Embeddings(object, reduction=reduction_name)
score_wide <- dcast(scores, cell + group ~ signature, value.var="value")
common_cells <- intersect(rownames(embedding), score_wide$cell)
if (length(common_cells)!=nrow(score_wide) || length(common_cells)<20) stop("Cells missing from embedding")
score_wide <- score_wide[match(common_cells,cell)]
result <- data.table(cell=common_cells, UMAP1=embedding[common_cells,1], UMAP2=embedding[common_cells,2], group=score_wide$group)
for (nm in setdiff(names(score_wide),c("cell","group"))) result[,(nm):=score_wide[[nm]]]
fwrite(result,file.path(out_dir,"GA_Existing_Embedding.csv"))
cat("Used reduction:",reduction_name,"; cells:",length(common_cells),"\n")

}
