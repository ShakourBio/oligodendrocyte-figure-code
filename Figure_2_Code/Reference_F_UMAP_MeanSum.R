################################################################################
# PEDIATRIC vs ADULT MATURE-OL ATAC UMAP VISUALIZATION
# DEPTH_NORM + QC: ADJUSTED MEAN AND ADJUSTED SUM
#
# This script does NOT recompute the validated normalization, QC adjustment,
# fragment counting, violin plots, or focused embeddings. It uses the accepted
# depth_norm + QC outputs from:
#
#   Ped_vs_Adult_Multiome/ATAC_DNQC_FragmentGA
#
# and generates a clean, independent UMAP visualization directory containing:
#
#   1. Continuous score maps
#   2. Joint quartile maps
#   3. Joint decile maps
#
# for BOTH:
#
#   - AdjMean: mean adjusted activity across matched signature genes
#   - AdjSum:  sum of adjusted activity across matched signature genes
#
# and for BOTH:
#
#   - Existing mature-OL UMAP
#   - Focused ATAC UMAP
#
# Sources:
#
#   - TSS +/-10 kb depth_norm + QC
#   - Fragment-based gene activity depth_norm + QC
#
# Quartiles and deciles are calculated jointly across Pediatric and Adult cells
# for each source, signature, and score type. Tied values receive the same
# empirical-rank bin and are not split arbitrarily between bins.
#
# No violin plots are generated or modified.
################################################################################

# ==============================================================================
# 0. REQUIRED PACKAGES
# ==============================================================================

required_packages <- c(
  "Seurat",
  "Signac",
  "Matrix",
  "data.table",
  "ggplot2",
  "patchwork",
  "viridisLite"
)

missing_packages <- required_packages[
  !vapply(
    required_packages,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]

if (length(missing_packages) > 0) {
  stop(
    "Missing required R packages: ",
    paste(missing_packages, collapse = ", "),
    "\nInstall them before running this script."
  )
}

suppressPackageStartupMessages({
  library(Seurat)
  library(Signac)
  library(Matrix)
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

set.seed(123)

# ==============================================================================
# 1. PATHS
# ==============================================================================

MULTIOME_ROOT <- paste0(
  "D:/Postdoc/Oligodendrocyte model/Human oligodendrocytes/Fund/Paper/",
  "Multiome_Datasets"
)

STEP5 <- file.path(
  MULTIOME_ROOT,
  "Joint_ESI1_donor2",
  "QC_publication_restart",
  "05_matureOL_0_2"
)

OBJECT_CANDIDATES <- c(
  file.path(
    STEP5,
    "5B_v3_short",
    "obj",
    "obj_5B_v3.rds"
  ),
  file.path(
    STEP5,
    "obj",
    "step5A_matureOL_0_2_object.rds"
  )
)

SAVE_ROOT <- paste0(
  "D:/Postdoc/Oligodendrocyte model/Human oligodendrocytes/Fund/Paper/",
  "Rsearch_Human_Epigenetics_main/Manuscript/March_23/Revisions_NC/",
  "Ped_vs_Adult_Multiome"
)

# Validated input results from the accepted depth_norm + QC analysis.
INPUT_ROOT <- file.path(
  SAVE_ROOT,
  "ATAC_DNQC_FragmentGA"
)

SCORE_FILE <- file.path(
  INPUT_ROOT,
  "tab",
  "Scores_Cell_Wide.csv"
)

FOCUSED_RDS <- c(
  TSS10 = file.path(
    INPUT_ROOT,
    "obj",
    "TSS10_Focused_Embedding.rds"
  ),
  GA = file.path(
    INPUT_ROOT,
    "obj",
    "GA_Focused_Embedding.rds"
  )
)

# New independent output directory.
OUT <- file.path(
  SAVE_ROOT,
  "ATAC_DNQC_UMAP_MeanSum"
)

UMAP_DIR <- file.path(OUT, "umap")
TAB_DIR <- file.path(OUT, "tab")
PDF_DIR <- file.path(OUT, "pdf")
LOG_DIR <- file.path(OUT, "log")

for (directory_path in c(UMAP_DIR, TAB_DIR, PDF_DIR, LOG_DIR)) {
  dir.create(
    directory_path,
    recursive = TRUE,
    showWarnings = FALSE
  )
}

RUN_LOG <- file.path(
  LOG_DIR,
  "run_log.txt"
)

writeLines(
  paste0(
    "ATAC UMAP mean/sum visualization started: ",
    Sys.time()
  ),
  RUN_LOG
)

log_msg <- function(...) {
  message_text <- paste0(
    format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    " | ",
    paste0(..., collapse = "")
  )

  cat(message_text, "\n")
  cat(
    message_text,
    "\n",
    file = RUN_LOG,
    append = TRUE
  )
}

# ==============================================================================
# 2. CONSTANTS
# ==============================================================================

PED <- "Pediatric_donor2"
ADULT <- "Adult_ESI1"

GROUP_LEVELS <- c(
  PED,
  ADULT
)

GROUP_COLORS <- c(
  Pediatric_donor2 = "#D73027",
  Adult_ESI1 = "#4575B4"
)

SIG_ORDER <- c(
  "Age_Signature",
  "Age_Stress_Death",
  "Age_Myelination",
  "Age_Immune"
)

SOURCE_ORDER <- c(
  "TSS10",
  "GA"
)

SOURCE_LABELS <- c(
  TSS10 = "TSS +/-10 kb",
  GA = "Gene activity"
)

SCORE_ORDER <- c(
  "AdjMean",
  "AdjSum"
)

SCORE_LABELS <- c(
  AdjMean = "Adjusted mean",
  AdjSum = "Adjusted sum"
)

MAP_ORDER <- c(
  "Existing",
  "Focused"
)

POINT_SIZE <- 0.78
POINT_ALPHA <- 0.82

QUARTILE_LEVELS <- paste0(
  "Q",
  seq_len(4)
)

DECILE_LEVELS <- paste0(
  "D",
  seq_len(10)
)

# The first bin is intentionally grey. Higher bins use an increasing
# perceptually uniform magma scale.
QUARTILE_COLORS <- c(
  Q1 = "#D9D9D9",
  stats::setNames(
    viridisLite::magma(
      3,
      begin = 0.35,
      end = 0.95
    ),
    paste0(
      "Q",
      2:4
    )
  )
)

DECILE_COLORS <- c(
  D1 = "#D9D9D9",
  stats::setNames(
    viridisLite::magma(
      9,
      begin = 0.22,
      end = 0.95
    ),
    paste0(
      "D",
      2:10
    )
  )
)

# ==============================================================================
# 3. GENERAL HELPERS
# ==============================================================================

first_existing <- function(paths) {
  existing_paths <- paths[
    file.exists(paths)
  ]

  if (length(existing_paths) == 0) {
    return(NA_character_)
  }

  existing_paths[1]
}

safe_name <- function(x) {
  gsub(
    "[^A-Za-z0-9]+",
    "_",
    x
  )
}

relative_path <- function(
  full_path,
  root_path
) {
  normalized_full <- normalizePath(
    full_path,
    winslash = "/",
    mustWork = FALSE
  )

  normalized_root <- normalizePath(
    root_path,
    winslash = "/",
    mustWork = FALSE
  )

  sub(
    paste0(
      "^",
      gsub(
        "([][{}()+*^$|\\\\?.])",
        "\\\\\\1",
        normalized_root
      ),
      "/?"
    ),
    "",
    normalized_full
  )
}

save_plot_both <- function(
  plot_object,
  stem,
  folder,
  width,
  height
) {
  dir.create(
    folder,
    recursive = TRUE,
    showWarnings = FALSE
  )

  jpg_path <- file.path(
    folder,
    paste0(
      stem,
      ".jpg"
    )
  )

  pdf_path <- file.path(
    folder,
    paste0(
      stem,
      ".pdf"
    )
  )

  ggsave(
    filename = jpg_path,
    plot = plot_object,
    width = width,
    height = height,
    units = "in",
    dpi = 500,
    bg = "white"
  )

  ggsave(
    filename = pdf_path,
    plot = plot_object,
    width = width,
    height = height,
    units = "in",
    bg = "white"
  )

  invisible(
    c(
      jpg_path,
      pdf_path
    )
  )
}

theme_umap <- function() {
  theme_classic(
    base_size = 11
  ) +
    theme(
      axis.title = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      plot.title = element_text(
        face = "bold",
        size = 11.5
      ),
      plot.subtitle = element_text(
        size = 9
      ),
      legend.title = element_text(
        size = 9
      ),
      legend.text = element_text(
        size = 8
      ),
      plot.margin = margin(
        5,
        5,
        5,
        5
      )
    )
}

# ==============================================================================
# 4. VALIDATION
# ==============================================================================

validate_required_files <- function() {
  object_file <- first_existing(
    OBJECT_CANDIDATES
  )

  required_file_table <- data.table(
    item = c(
      "Mature-OL Seurat object",
      "Cell-level score table",
      "TSS10 focused embedding",
      "Gene-activity focused embedding"
    ),
    path = c(
      object_file,
      SCORE_FILE,
      FOCUSED_RDS[["TSS10"]],
      FOCUSED_RDS[["GA"]]
    )
  )

  required_file_table[
    ,
    exists := !is.na(path) &
      file.exists(path)
  ]

  fwrite(
    required_file_table,
    file.path(
      TAB_DIR,
      "Input_File_Audit.csv"
    )
  )

  missing_rows <- required_file_table[
    exists == FALSE
  ]

  if (nrow(missing_rows) > 0) {
    stop(
      "Required validated input files are missing:\n",
      paste(
        paste0(
          missing_rows$item,
          ": ",
          missing_rows$path
        ),
        collapse = "\n"
      ),
      "\n\nRun the accepted ATAC_DNQC_FragmentGA workflow first."
    )
  }

  object_file
}

# ==============================================================================
# 5. JOINT QUARTILES AND DECILES
# ==============================================================================

make_empirical_bin <- function(
  values,
  number_of_bins,
  prefix
) {
  numeric_values <- as.numeric(values)

  numeric_values[
    !is.finite(numeric_values)
  ] <- NA_real_

  n_valid <- sum(
    !is.na(numeric_values)
  )

  output <- rep(
    NA_character_,
    length(numeric_values)
  )

  if (n_valid == 0) {
    return(
      factor(
        output,
        levels = paste0(
          prefix,
          seq_len(number_of_bins)
        ),
        ordered = TRUE
      )
    )
  }

  empirical_rank <- rank(
    numeric_values,
    ties.method = "average",
    na.last = "keep"
  )

  empirical_percentile <- (
    empirical_rank - 0.5
  ) / n_valid

  bin_number <- ceiling(
    empirical_percentile *
      number_of_bins
  )

  bin_number <- pmax(
    1,
    pmin(
      number_of_bins,
      bin_number
    )
  )

  output[
    !is.na(bin_number)
  ] <- paste0(
    prefix,
    bin_number[
      !is.na(bin_number)
    ]
  )

  factor(
    output,
    levels = paste0(
      prefix,
      seq_len(number_of_bins)
    ),
    ordered = TRUE
  )
}

add_joint_bins <- function(score_long) {
  result <- copy(
    score_long
  )

  result[
    ,
    Quartile := make_empirical_bin(
      value,
      number_of_bins = 4,
      prefix = "Q"
    ),
    by = .(
      source,
      signature,
      score_type
    )
  ]

  result[
    ,
    Decile := make_empirical_bin(
      value,
      number_of_bins = 10,
      prefix = "D"
    ),
    by = .(
      source,
      signature,
      score_type
    )
  ]

  result[
    ,
    empirical_percentile := {
      current_values <- as.numeric(
        value
      )

      current_values[
        !is.finite(current_values)
      ] <- NA_real_

      n_valid <- sum(
        !is.na(current_values)
      )

      if (n_valid == 0) {
        rep(
          NA_real_,
          .N
        )
      } else {
        (
          rank(
            current_values,
            ties.method = "average",
            na.last = "keep"
          ) -
            0.5
        ) /
          n_valid
      }
    },
    by = .(
      source,
      signature,
      score_type
    )
  ]

  result[]
}

make_threshold_table <- function(
  score_long
) {
  probabilities <- unique(
    c(
      seq(
        0,
        1,
        by = 0.10
      ),
      seq(
        0,
        1,
        by = 0.25
      )
    )
  )

  probabilities <- sort(
    probabilities
  )

  rbindlist(
    lapply(
      split(
        score_long,
        by = c(
          "source",
          "signature",
          "score_type"
        ),
        keep.by = TRUE
      ),
      function(current_table) {
        current_values <- current_table$value[
          is.finite(
            current_table$value
          )
        ]

        if (length(current_values) == 0) {
          return(NULL)
        }

        quantile_values <- stats::quantile(
          current_values,
          probs = probabilities,
          na.rm = TRUE,
          names = FALSE,
          type = 7
        )

        data.table(
          source = current_table$source[1],
          signature = as.character(
            current_table$signature[1]
          ),
          score_type = current_table$score_type[1],
          probability = probabilities,
          quantile_value = as.numeric(
            quantile_values
          ),
          n_cells = length(
            current_values
          )
        )
      }
    ),
    fill = TRUE
  )
}

# ==============================================================================
# 6. LOAD VALIDATED SCORES
# ==============================================================================

OBJECT_FILE <- validate_required_files()

log_msg(
  "Loading validated cell-level scores: ",
  SCORE_FILE
)

scores_wide <- fread(
  SCORE_FILE
)

required_score_columns <- c(
  "cell",
  "group",
  "source",
  "signature",
  "n_genes",
  "AdjMean",
  "AdjSum"
)

missing_score_columns <- setdiff(
  required_score_columns,
  colnames(scores_wide)
)

if (length(missing_score_columns) > 0) {
  stop(
    "The score table is missing required columns: ",
    paste(
      missing_score_columns,
      collapse = ", "
    )
  )
}

scores_wide <- scores_wide[
  source %in% SOURCE_ORDER &
    signature %in% SIG_ORDER &
    group %in% GROUP_LEVELS
]

if (nrow(scores_wide) == 0) {
  stop(
    "No TSS10 or GA signature scores were found in ",
    SCORE_FILE
  )
}

duplicate_scores <- scores_wide[
  ,
  .N,
  by = .(
    cell,
    source,
    signature
  )
][
  N != 1
]

if (nrow(duplicate_scores) > 0) {
  fwrite(
    duplicate_scores,
    file.path(
      TAB_DIR,
      "Duplicate_Score_Audit.csv"
    )
  )

  stop(
    "The validated score table contains duplicate cell/source/signature rows. ",
    "See tab/Duplicate_Score_Audit.csv."
  )
}

cell_group_audit <- scores_wide[
  ,
  .(
    n_group_values = uniqueN(
      group
    ),
    group = paste(
      sort(
        unique(
          group
        )
      ),
      collapse = ";"
    )
  ),
  by = cell
]

conflicting_groups <- cell_group_audit[
  n_group_values != 1
]

if (nrow(conflicting_groups) > 0) {
  fwrite(
    conflicting_groups,
    file.path(
      TAB_DIR,
      "Cell_Group_Conflict_Audit.csv"
    )
  )

  stop(
    "Some cells have conflicting Pediatric/Adult labels. ",
    "See tab/Cell_Group_Conflict_Audit.csv."
  )
}

cell_groups <- unique(
  scores_wide[
    ,
    .(
      cell,
      group
    )
  ]
)

cell_groups[
  ,
  group := factor(
    group,
    levels = GROUP_LEVELS
  )
]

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
  measure.vars = SCORE_ORDER,
  variable.name = "score_type",
  value.name = "value"
)

scores_long[
  ,
  source := factor(
    source,
    levels = SOURCE_ORDER
  )
]

scores_long[
  ,
  signature := factor(
    signature,
    levels = SIG_ORDER
  )
]

scores_long[
  ,
  score_type := factor(
    score_type,
    levels = SCORE_ORDER
  )
]

scores_long[
  ,
  group := factor(
    group,
    levels = GROUP_LEVELS
  )
]

nonfinite_scores <- scores_long[
  !is.finite(value)
]

if (nrow(nonfinite_scores) > 0) {
  fwrite(
    nonfinite_scores,
    file.path(
      TAB_DIR,
      "Nonfinite_Score_Audit.csv"
    )
  )

  stop(
    "Non-finite adjusted signature scores were found. ",
    "See tab/Nonfinite_Score_Audit.csv."
  )
}

scores_long <- add_joint_bins(
  scores_long
)

fwrite(
  scores_long,
  file.path(
    TAB_DIR,
    "UMAP_Cell_Scores_Bins.csv"
  )
)

threshold_table <- make_threshold_table(
  scores_long
)

fwrite(
  threshold_table,
  file.path(
    TAB_DIR,
    "UMAP_Score_Thresholds.csv"
  )
)

quartile_summary <- scores_long[
  ,
  .(
    n_cells = .N,
    minimum = min(
      value,
      na.rm = TRUE
    ),
    maximum = max(
      value,
      na.rm = TRUE
    ),
    Pediatric_cells = sum(
      group == PED
    ),
    Adult_cells = sum(
      group == ADULT
    )
  ),
  by = .(
    source,
    signature,
    score_type,
    Quartile
  )
]

decile_summary <- scores_long[
  ,
  .(
    n_cells = .N,
    minimum = min(
      value,
      na.rm = TRUE
    ),
    maximum = max(
      value,
      na.rm = TRUE
    ),
    Pediatric_cells = sum(
      group == PED
    ),
    Adult_cells = sum(
      group == ADULT
    )
  ),
  by = .(
    source,
    signature,
    score_type,
    Decile
  )
]

fwrite(
  quartile_summary,
  file.path(
    TAB_DIR,
    "UMAP_Quartile_Summary.csv"
  )
)

fwrite(
  decile_summary,
  file.path(
    TAB_DIR,
    "UMAP_Decile_Summary.csv"
  )
)

# ==============================================================================
# 7. LOAD EXISTING MATURE-OL UMAP
# ==============================================================================

log_msg(
  "Loading mature-OL object: ",
  OBJECT_FILE
)

mature_object <- readRDS(
  OBJECT_FILE
)

available_reductions <- Reductions(
  mature_object
)

existing_reduction <- if (
  "wnn.umap" %in% available_reductions
) {
  "wnn.umap"
} else {
  umap_candidates <- grep(
    "umap",
    available_reductions,
    ignore.case = TRUE,
    value = TRUE
  )

  if (length(umap_candidates) == 0) {
    stop(
      "The mature-OL object contains no UMAP reduction."
    )
  }

  umap_candidates[1]
}

existing_embedding_matrix <- Embeddings(
  mature_object,
  reduction = existing_reduction
)

if (
  ncol(existing_embedding_matrix) < 2 ||
    is.null(
      rownames(existing_embedding_matrix)
    )
) {
  stop(
    "The selected existing UMAP reduction is invalid: ",
    existing_reduction
  )
}

existing_embedding <- data.table(
  cell = rownames(
    existing_embedding_matrix
  ),
  UMAP1 = as.numeric(
    existing_embedding_matrix[, 1]
  ),
  UMAP2 = as.numeric(
    existing_embedding_matrix[, 2]
  )
)

existing_embedding <- merge(
  existing_embedding,
  cell_groups,
  by = "cell",
  all = FALSE,
  sort = FALSE
)

if (nrow(existing_embedding) < 20) {
  stop(
    "Too few score-bearing cells overlap the existing mature-OL UMAP."
  )
}

fwrite(
  existing_embedding,
  file.path(
    TAB_DIR,
    "Existing_UMAP_Coordinates.csv"
  )
)

# ==============================================================================
# 8. LOAD FOCUSED EMBEDDINGS
# ==============================================================================

load_focused_embedding <- function(
  source_name,
  rds_path
) {
  log_msg(
    "Loading focused embedding for ",
    source_name,
    ": ",
    rds_path
  )

  focused_object <- readRDS(
    rds_path
  )

  if (
    is.list(focused_object) &&
      "embedding_table" %in% names(focused_object)
  ) {
    embedding_table <- as.data.table(
      focused_object$embedding_table
    )
  } else if (
    is.list(focused_object) &&
      all(
        c(
          "umap",
          "cluster"
        ) %in%
          names(focused_object)
      )
  ) {
    umap_matrix <- focused_object$umap

    embedding_table <- data.table(
      cell = rownames(
        umap_matrix
      ),
      UMAP1 = as.numeric(
        umap_matrix[, 1]
      ),
      UMAP2 = as.numeric(
        umap_matrix[, 2]
      ),
      cluster = as.character(
        focused_object$cluster[
          rownames(
            umap_matrix
          )
        ]
      )
    )
  } else {
    stop(
      "Unrecognized focused embedding RDS structure for ",
      source_name,
      ": ",
      rds_path
    )
  }

  required_embedding_columns <- c(
    "cell",
    "UMAP1",
    "UMAP2"
  )

  missing_embedding_columns <- setdiff(
    required_embedding_columns,
    colnames(embedding_table)
  )

  if (length(missing_embedding_columns) > 0) {
    stop(
      "Focused embedding for ",
      source_name,
      " is missing columns: ",
      paste(
        missing_embedding_columns,
        collapse = ", "
      )
    )
  }

  if (!"cluster" %in% colnames(embedding_table)) {
    embedding_table[
      ,
      cluster := NA_character_
    ]
  }

  embedding_table <- embedding_table[
    ,
    .(
      cell = as.character(
        cell
      ),
      UMAP1 = as.numeric(
        UMAP1
      ),
      UMAP2 = as.numeric(
        UMAP2
      ),
      cluster = as.character(
        cluster
      )
    )
  ]

  if (
    anyDuplicated(
      embedding_table$cell
    )
  ) {
    stop(
      "Duplicated cells were found in the focused embedding for ",
      source_name
    )
  }

  embedding_table <- merge(
    embedding_table,
    cell_groups,
    by = "cell",
    all = FALSE,
    sort = FALSE
  )

  if (nrow(embedding_table) < 20) {
    stop(
      "Too few score-bearing cells overlap the focused embedding for ",
      source_name
    )
  }

  embedding_table[
    ,
    cluster := factor(
      cluster
    )
  ]

  embedding_table
}

focused_embeddings <- lapply(
  SOURCE_ORDER,
  function(source_name) {
    load_focused_embedding(
      source_name = source_name,
      rds_path = FOCUSED_RDS[[source_name]]
    )
  }
)

names(focused_embeddings) <- SOURCE_ORDER

for (source_name in SOURCE_ORDER) {
  fwrite(
    focused_embeddings[[source_name]],
    file.path(
      TAB_DIR,
      paste0(
        source_name,
        "_Focused_UMAP_Coordinates.csv"
      )
    )
  )
}

# ==============================================================================
# 9. GROUP AND CLUSTER MAPS
# ==============================================================================

make_group_plot <- function(
  embedding_table,
  title_text,
  subtitle_text
) {
  ggplot(
    embedding_table,
    aes(
      x = UMAP1,
      y = UMAP2,
      color = group
    )
  ) +
    geom_point(
      size = POINT_SIZE,
      alpha = 0.76
    ) +
    scale_color_manual(
      values = GROUP_COLORS,
      breaks = GROUP_LEVELS,
      drop = FALSE
    ) +
    labs(
      title = title_text,
      subtitle = subtitle_text,
      color = NULL
    ) +
    coord_equal() +
    theme_umap()
}

make_cluster_plot <- function(
  embedding_table,
  title_text,
  subtitle_text
) {
  plot_data <- embedding_table[
    !is.na(cluster)
  ]

  if (nrow(plot_data) == 0) {
    return(NULL)
  }

  ggplot(
    plot_data,
    aes(
      x = UMAP1,
      y = UMAP2,
      color = cluster
    )
  ) +
    geom_point(
      size = POINT_SIZE,
      alpha = 0.78
    ) +
    labs(
      title = title_text,
      subtitle = subtitle_text,
      color = "Cluster"
    ) +
    coord_equal() +
    theme_umap()
}

existing_group_plot <- make_group_plot(
  embedding_table = existing_embedding,
  title_text = "Existing mature-OL UMAP",
  subtitle_text = "Pediatric versus Adult"
)

save_plot_both(
  existing_group_plot,
  "Existing_Group",
  UMAP_DIR,
  width = 5.2,
  height = 4.6
)

focused_group_plots <- list()
focused_cluster_plots <- list()

for (source_name in SOURCE_ORDER) {
  source_label <- SOURCE_LABELS[[source_name]]

  focused_group_plots[[source_name]] <- make_group_plot(
    embedding_table = focused_embeddings[[source_name]],
    title_text = "Focused ATAC UMAP",
    subtitle_text = source_label
  )

  focused_cluster_plots[[source_name]] <- make_cluster_plot(
    embedding_table = focused_embeddings[[source_name]],
    title_text = "Focused ATAC reclustering",
    subtitle_text = source_label
  )

  source_base_folder <- file.path(
    UMAP_DIR,
    source_name,
    "Focused"
  )

  save_plot_both(
    focused_group_plots[[source_name]],
    paste0(
      source_name,
      "_Focused_Group"
    ),
    source_base_folder,
    width = 5.2,
    height = 4.6
  )

  if (!is.null(focused_cluster_plots[[source_name]])) {
    save_plot_both(
      focused_cluster_plots[[source_name]],
      paste0(
        source_name,
        "_Focused_Cluster"
      ),
      source_base_folder,
      width = 5.2,
      height = 4.6
    )
  }
}

# ==============================================================================
# 10. SCORE UMAP PLOTS
# ==============================================================================

make_score_plot <- function(
  embedding_table,
  score_table,
  source_name,
  signature_name,
  score_name,
  map_name,
  display_mode
) {
  current_scores <- score_table[
    source == source_name &
      signature == signature_name &
      score_type == score_name
  ]

  if (nrow(current_scores) == 0) {
    stop(
      "No scores found for ",
      source_name,
      " / ",
      signature_name,
      " / ",
      score_name
    )
  }

  current_scores <- current_scores[
    ,
    .(
      cell,
      value,
      Quartile,
      Decile
    )
  ]

  plot_data <- merge(
    embedding_table,
    current_scores,
    by = "cell",
    all = FALSE,
    sort = FALSE
  )

  if (nrow(plot_data) < 20) {
    stop(
      "Too few overlapping cells for ",
      map_name,
      " / ",
      source_name,
      " / ",
      signature_name,
      " / ",
      score_name
    )
  }

  map_label <- if (map_name == "Existing") {
    "Existing mature-OL UMAP"
  } else {
    "Focused ATAC UMAP"
  }

  source_label <- SOURCE_LABELS[[source_name]]
  score_label <- SCORE_LABELS[[score_name]]
  signature_label <- gsub(
    "_",
    " ",
    signature_name
  )

  if (display_mode == "Continuous") {
    setorder(
      plot_data,
      value
    )

    return(
      ggplot(
        plot_data,
        aes(
          x = UMAP1,
          y = UMAP2,
          color = value
        )
      ) +
        geom_point(
          size = POINT_SIZE,
          alpha = POINT_ALPHA
        ) +
        scale_color_viridis_c(
          option = "magma",
          na.value = "#E6E6E6"
        ) +
        labs(
          title = signature_label,
          subtitle = paste0(
            map_label,
            " | ",
            source_label,
            " | ",
            score_label,
            " | Continuous"
          ),
          color = score_name
        ) +
        coord_equal() +
        theme_umap()
    )
  }

  if (display_mode == "Quartile") {
    plot_data[
      ,
      Quartile := factor(
        Quartile,
        levels = QUARTILE_LEVELS,
        ordered = TRUE
      )
    ]

    setorder(
      plot_data,
      Quartile
    )

    return(
      ggplot(
        plot_data,
        aes(
          x = UMAP1,
          y = UMAP2,
          color = Quartile
        )
      ) +
        geom_point(
          size = POINT_SIZE,
          alpha = POINT_ALPHA
        ) +
        scale_color_manual(
          values = QUARTILE_COLORS,
          breaks = QUARTILE_LEVELS,
          drop = FALSE,
          na.value = "#E6E6E6"
        ) +
        labs(
          title = signature_label,
          subtitle = paste0(
            map_label,
            " | ",
            source_label,
            " | ",
            score_label,
            " | Joint quartiles"
          ),
          color = "Quartile"
        ) +
        coord_equal() +
        theme_umap()
    )
  }

  if (display_mode == "Decile") {
    plot_data[
      ,
      Decile := factor(
        Decile,
        levels = DECILE_LEVELS,
        ordered = TRUE
      )
    ]

    setorder(
      plot_data,
      Decile
    )

    return(
      ggplot(
        plot_data,
        aes(
          x = UMAP1,
          y = UMAP2,
          color = Decile
        )
      ) +
        geom_point(
          size = POINT_SIZE,
          alpha = POINT_ALPHA
        ) +
        scale_color_manual(
          values = DECILE_COLORS,
          breaks = DECILE_LEVELS,
          drop = FALSE,
          na.value = "#E6E6E6"
        ) +
        labs(
          title = signature_label,
          subtitle = paste0(
            map_label,
            " | ",
            source_label,
            " | ",
            score_label,
            " | Joint deciles"
          ),
          color = "Decile"
        ) +
        coord_equal() +
        theme_umap()
    )
  }

  stop(
    "Unknown display mode: ",
    display_mode
  )
}

# Store only combined plots in memory for the final PDF.
combined_plot_collection <- list()

for (source_name in SOURCE_ORDER) {
  for (map_name in MAP_ORDER) {
    embedding_table <- if (map_name == "Existing") {
      existing_embedding
    } else {
      focused_embeddings[[source_name]]
    }

    for (score_name in SCORE_ORDER) {
      output_folder <- file.path(
        UMAP_DIR,
        source_name,
        map_name,
        score_name
      )

      dir.create(
        output_folder,
        recursive = TRUE,
        showWarnings = FALSE
      )

      version_collections <- list(
        Continuous = list(),
        Quartile = list(),
        Decile = list()
      )

      for (display_mode in names(version_collections)) {
        for (signature_name in SIG_ORDER) {
          current_plot <- make_score_plot(
            embedding_table = embedding_table,
            score_table = scores_long,
            source_name = source_name,
            signature_name = signature_name,
            score_name = score_name,
            map_name = map_name,
            display_mode = display_mode
          )

          version_collections[[display_mode]][[signature_name]] <- current_plot

          mode_short <- switch(
            display_mode,
            Continuous = "Cont",
            Quartile = "Q4",
            Decile = "D10"
          )

          file_stem <- paste(
            source_name,
            map_name,
            score_name,
            safe_name(signature_name),
            mode_short,
            sep = "_"
          )

          save_plot_both(
            plot_object = current_plot,
            stem = file_stem,
            folder = output_folder,
            width = 5.2,
            height = 4.6
          )
        }

        mode_short <- switch(
          display_mode,
          Continuous = "Cont",
          Quartile = "Q4",
          Decile = "D10"
        )

        mode_panel <- wrap_plots(
          version_collections[[display_mode]],
          ncol = 4
        ) +
          plot_annotation(
            title = paste0(
              SOURCE_LABELS[[source_name]],
              " | ",
              map_name,
              " UMAP | ",
              SCORE_LABELS[[score_name]],
              " | ",
              display_mode
            )
          )

        save_plot_both(
          plot_object = mode_panel,
          stem = paste(
            source_name,
            map_name,
            score_name,
            mode_short,
            "All",
            sep = "_"
          ),
          folder = output_folder,
          width = 13.2,
          height = 4.8
        )
      }

      all_twelve_plots <- c(
        version_collections[["Continuous"]],
        version_collections[["Quartile"]],
        version_collections[["Decile"]]
      )

      all_panel <- wrap_plots(
        all_twelve_plots,
        ncol = 4,
        byrow = TRUE
      ) +
        plot_annotation(
          title = paste0(
            SOURCE_LABELS[[source_name]],
            " depth_norm + QC | ",
            map_name,
            " UMAP | ",
            SCORE_LABELS[[score_name]]
          ),
          subtitle = paste0(
            "Rows: continuous, joint quartiles, joint deciles. ",
            "Quartiles and deciles use Pediatric and Adult cells together."
          )
        )

      combined_key <- paste(
        source_name,
        map_name,
        score_name,
        sep = "__"
      )

      combined_plot_collection[[combined_key]] <- all_panel

      save_plot_both(
        plot_object = all_panel,
        stem = paste(
          source_name,
          map_name,
          score_name,
          "All12",
          sep = "_"
        ),
        folder = output_folder,
        width = 13.2,
        height = 13.0
      )

      print(
        all_panel
      )
    }
  }
}

# ==============================================================================
# 11. COMBINED PDF
# ==============================================================================

combined_pdf_path <- file.path(
  PDF_DIR,
  "ATAC_DNQC_UMAP_MeanSum.pdf"
)

grDevices::pdf(
  file = combined_pdf_path,
  width = 13.2,
  height = 13.0,
  onefile = TRUE
)

print(
  existing_group_plot
)

for (source_name in SOURCE_ORDER) {
  print(
    focused_group_plots[[source_name]]
  )

  if (!is.null(focused_cluster_plots[[source_name]])) {
    print(
      focused_cluster_plots[[source_name]]
    )
  }
}

for (source_name in SOURCE_ORDER) {
  for (map_name in MAP_ORDER) {
    for (score_name in SCORE_ORDER) {
      combined_key <- paste(
        source_name,
        map_name,
        score_name,
        sep = "__"
      )

      print(
        combined_plot_collection[[combined_key]]
      )
    }
  }
}

grDevices::dev.off()

# ==============================================================================
# 12. FIGURE INDEX
# ==============================================================================

figure_files <- list.files(
  UMAP_DIR,
  pattern = "\\.(jpg|pdf)$",
  recursive = TRUE,
  full.names = TRUE
)

figure_index <- data.table(
  file_name = basename(
    figure_files
  ),
  relative_path = vapply(
    figure_files,
    relative_path,
    character(1),
    root_path = OUT
  ),
  extension = tolower(
    tools::file_ext(
      figure_files
    )
  )
)

setorder(
  figure_index,
  relative_path
)

fwrite(
  figure_index,
  file.path(
    TAB_DIR,
    "Figure_Index.csv"
  )
)

# ==============================================================================
# 13. README AND SESSION INFORMATION
# ==============================================================================

readme_text <- paste0(
  "PEDIATRIC vs ADULT MATURE-OL ATAC UMAP VISUALIZATION\n\n",
  "Output directory:\n",
  OUT,
  "\n\n",
  "Validated input analysis:\n",
  INPUT_ROOT,
  "\n\n",
  "This script does not recompute normalization, QC adjustment, fragment ",
  "counting, violin plots, or UMAP coordinates. It uses the accepted ",
  "depth_norm + QC cell-level scores and the accepted existing/focused ",
  "UMAP coordinates.\n\n",
  "Sources:\n",
  "1. TSS +/-10 kb depth_norm + QC\n",
  "2. Fragment-based gene activity depth_norm + QC\n\n",
  "Scores:\n",
  "1. AdjMean: mean adjusted activity across matched genes in the signature. ",
  "This is preferable for comparing signatures with different gene-set sizes.\n",
  "2. AdjSum: accumulated adjusted activity across matched genes. This is ",
  "appropriate for Pediatric-versus-Adult comparison within the same signature, ",
  "but its scale depends on signature size.\n\n",
  "UMAP versions for every source/signature/score:\n",
  "1. Continuous\n",
  "2. Joint quartiles: Q1-Q4\n",
  "3. Joint deciles: D1-D10\n\n",
  "Binning rule:\n",
  "Quartiles and deciles are calculated jointly across Pediatric and Adult ",
  "cells for each source, signature, and score. Empirical average ranks are ",
  "used so exactly tied values remain in the same bin rather than being split ",
  "arbitrarily. Consequently, tied/sparse values can produce unequal bin sizes ",
  "or an empty nominal bin; this is intentional and scientifically preferable ",
  "to breaking ties artificially.\n\n",
  "Color rule:\n",
  "Q1 and D1 are grey. Higher bins use an increasing magma palette.\n\n",
  "Main combined PDF:\n",
  combined_pdf_path,
  "\n\n",
  "Main audit tables:\n",
  "tab/UMAP_Cell_Scores_Bins.csv\n",
  "tab/UMAP_Score_Thresholds.csv\n",
  "tab/UMAP_Quartile_Summary.csv\n",
  "tab/UMAP_Decile_Summary.csv\n",
  "tab/Figure_Index.csv\n\n",
  "No violin plots are generated or modified by this script.\n"
)

writeLines(
  readme_text,
  file.path(
    OUT,
    "README.txt"
  )
)

writeLines(
  capture.output(
    sessionInfo()
  ),
  file.path(
    LOG_DIR,
    "sessionInfo.txt"
  )
)

log_msg(
  "Analysis completed successfully."
)

log_msg(
  "Output directory: ",
  OUT
)

log_msg(
  "Combined PDF: ",
  combined_pdf_path
)

cat("\nCompleted successfully.\n")
cat("Output directory:\n", OUT, "\n\n")
cat("Combined PDF:\n", combined_pdf_path, "\n\n")
cat(
  "Main TSS10 focused adjusted-mean panel:\n",
  file.path(
    UMAP_DIR,
    "TSS10",
    "Focused",
    "AdjMean",
    "TSS10_Focused_AdjMean_All12.jpg"
  ),
  "\n"
)
cat(
  "Main TSS10 focused adjusted-sum panel:\n",
  file.path(
    UMAP_DIR,
    "TSS10",
    "Focused",
    "AdjSum",
    "TSS10_Focused_AdjSum_All12.jpg"
  ),
  "\n"
)
