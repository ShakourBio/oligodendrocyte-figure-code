# Figure 4E/F: signature scores, decile UMAPs and score comparisons
# Input: processed Seurat object with ACTIVITY counts/data, sample labels and wnn.umap.
# Dependencies: Seurat, Matrix, ggplot2 and patchwork. See usage at the end.
score_figure4ef <- function(object, gmt_file) {
  counts <- object[["ACTIVITY"]]@counts
  logdata <- object[["ACTIVITY"]]@data
  stopifnot(identical(dimnames(counts), dimnames(logdata)))
  if (anyDuplicated(toupper(rownames(logdata)))) stop("Ambiguous case-folded features")
  entries <- strsplit(readLines(gmt_file, warn=FALSE), "\t", fixed=TRUE)
  keys <- vapply(entries, function(x) x[1], "")
  required <- c(Age="Age_Signature", Stress="Age_Stress_Death", Myelin="Age_Myelination", Immune="Age_Immune")
  if (anyDuplicated(keys) || !all(required %in% keys)) stop("GMT keys missing or duplicated")
  sets <- entries[match(required, keys)]
  names(sets) <- names(required)
  sets <- lapply(sets, function(x) unique(x[-c(1, 2)][nzchar(x[-c(1, 2)])]))
  mapped <- lapply(sets, function(x) unique(rownames(logdata)[match(toupper(x), toupper(rownames(logdata)), nomatch=0)]))
  missing <- lapply(sets, function(x) x[!toupper(x) %in% toupper(rownames(logdata))])
  scores <- data.frame(row.names=colnames(logdata))
  for (n in names(mapped)) {
    gg <- mapped[[n]]
    if (!length(gg)) stop(paste("No matched genes for", n))
    x <- as.matrix(logdata[gg, , drop=FALSE])
    # Joint median/MAD; mean/SD fallback when MAD is zero.
    if (any(!is.finite(x))) stop("Non-finite activity")
    ctr <- apply(x, 1, median)
    sc <- apply(x, 1, mad, constant=1.4826)
    bad <- !is.finite(sc) | sc <= 0
    ctr[bad] <- rowMeans(x)[bad]
    sc[bad] <- apply(x, 1, sd)[bad]
    sc[!is.finite(sc) | sc <= 0] <- 1
    z <- sweep(sweep(x, 1, ctr, "-"), 1, sc, "/")
    z[z > 5] <- 5; z[z < -5] <- -5
    scores[[paste0("Z_", n)]] <- colSums(z)
    scores[[paste0("A_", n)]] <- as.numeric(Matrix::colSums(logdata[gg, , drop=FALSE]))
    scores[[paste0("B_", n)]] <- as.numeric(Matrix::colSums(counts[gg, , drop=FALSE] > 0))
    
  }
  list(scores=scores, matched=mapped, missing=missing)
}

run_figure4ef <- function(input_rds, gmt_file, out_dir) {
  stopifnot(file.exists(input_rds), file.exists(gmt_file))
  if (file.exists(out_dir)) stop("Choose a new output directory")
  for (pkg in c("Seurat", "Matrix", "ggplot2", "patchwork")) if (!requireNamespace(pkg, quietly=TRUE)) stop(paste("Missing package:", pkg))
  suppressPackageStartupMessages(library(ggplot2))
  suppressPackageStartupMessages(library(patchwork))
  obj <- readRDS(input_rds)
  result <- score_figure4ef(obj, gmt_file)
  f4_cells <- data.frame(cell=colnames(obj), sample=as.character(obj$sample), result$scores, check.names=FALSE)
  emb <- Seurat::Embeddings(obj, "wnn.umap")
  stopifnot(identical(rownames(result$scores), f4_cells$cell), identical(rownames(emb), f4_cells$cell), all(is.finite(emb)), setequal(unique(f4_cells$sample), c("Ctrl", "ESI1")))
  stopifnot(nrow(f4_cells)>1, all(is.finite(as.matrix(result$scores))))
  f4_A <- c("A_Age", "A_Myelin", "A_Immune", "A_Stress")
  f4_Z <- c("Z_Age", "Z_Myelin", "Z_Immune", "Z_Stress")
  f4_labels <- c("Age", "Myelination related", "Immune", "Stress/death")
  f4_strips <- c("white", "#DFC9DF", "#BEBFEF", "#FFFF00")
  f4_colors <- setNames(c("#BDBDBD", "#D9EAF4", "#B3D5E8", "#74ADD1", "#4575B4", "#FFFFBF", "#FEE090", "#FDAE61", "#F46D43", "#A50026"), paste0("D", 1:10))
  f4_k <- data.frame(legend_label=c("D1 (lowest)", paste0("D", 2:9), "D10 (highest)"))
  f4_decile <- function(x) factor(paste0("D", pmin(10, floor((rank(x, ties.method="average")-1)/(length(x)-1)*10)+1)), levels=paste0("D", 1:10))
  f4_e <- do.call(rbind, lapply(f4_A, function(n) data.frame(cell=f4_cells$cell, sample=f4_cells$sample, feature=n, score=f4_cells[[n]], x=emb[,1], y=emb[,2], decile=f4_decile(f4_cells[[n]]))))
  if (!dir.create(out_dir)) stop("Could not create output directory")
  f4_work <- out_dir
  write.csv(f4_cells, file.path(out_dir, "cell_scores.csv"), row.names=FALSE)
  write.csv(f4_e, file.path(out_dir, "activity_deciles.csv"), row.names=FALSE)
  saveRDS(list(scores=f4_cells, embedding=emb, matched=result$matched, missing=result$missing), file.path(out_dir, "analysis_data.rds"))
  writeLines(capture.output(sessionInfo()), file.path(out_dir, "session_info.txt"))
  f4_previous_plot <- ggplot2::get_last_plot()
  on.exit(ggplot2::set_last_plot(f4_previous_plot), add=TRUE)
  # E: joint activity deciles and sample outlines.
f4_make_E <- function(i) ggplot(f4_e[f4_e$feature==f4_A[i], ], aes(x=x, y=y, fill=decile, colour=sample)) +
  geom_point(shape=21, size=1, stroke=0.08) +
  scale_fill_manual(values=f4_colors, breaks=paste0("D", 1:10), labels=f4_k$legend_label, name="Decile", drop=FALSE) +
  scale_colour_manual(values=c(Ctrl="#2C7BB6", ESI1="#D7191C"), guide="none") +
  guides(fill=guide_legend(override.aes=list(colour="black", size=2, stroke=0.3))) +
  coord_equal() + facet_wrap(~feature, labeller=as_labeller(setNames(f4_labels, f4_A))) +
  theme_void(base_size=9) + theme(strip.background=element_rect(fill=f4_strips[i], colour=NA), strip.text=element_text(face="bold"), legend.position="right", plot.margin=margin(1,1,1,1))
f4_E <- wrap_plots(lapply(1:4, f4_make_E), ncol=2, guides="collect")
# F: saved standardized sums; cell-level two-sided Wilcoxon with BH across four.
f4_f_list <- lapply(f4_Z, function(n) data.frame(sample=factor(f4_cells$sample, levels=c("Ctrl","ESI1")), score=f4_cells[[n]]))
stopifnot(all(vapply(f4_f_list, function(d) !anyNA(d$sample) && all(is.finite(d$score)), logical(1))))
f4_p <- vapply(f4_f_list, function(d) wilcox.test(score ~ sample, data=d, alternative="two.sided", exact=FALSE, correct=FALSE)$p.value, numeric(1))
f4_q <- p.adjust(f4_p, method="BH")
f4_stars <- ifelse(f4_q < 0.0001, "****", ifelse(f4_q < 0.001, "***", ifelse(f4_q < 0.01, "**", ifelse(f4_q < 0.05, "*", "ns"))))
f4_stats <- data.frame(signature=f4_labels, score=f4_Z, p=f4_p, q_BH_four=f4_q, stars=f4_stars)
f4_make_F <- function(i) ggplot(transform(f4_f_list[[i]], signature=f4_labels[i]), aes(x=sample, y=score, fill=sample)) +
  geom_violin(width=0.85, trim=TRUE, colour="black", linewidth=0.25) +
  geom_boxplot(width=0.13, fill=NA, outlier.shape=NA, linewidth=0.25) +
  annotate("text", x=1.5, y=max(f4_f_list[[i]]$score)+0.08*diff(range(f4_f_list[[i]]$score)), label=f4_stars[i], size=3.5) +
  scale_fill_manual(values=c(Ctrl="#7396BB", ESI1="#CE777E"), guide="none") + # approximate paper raster colors
  scale_x_discrete(labels=c(Ctrl="Control", ESI1="ESI1")) +
  facet_wrap(~signature) + labs(x=NULL, y=if(i==1) "Summed standardized activity (Zsum)" else NULL) +
  theme_classic(base_size=9) + theme(strip.background=element_rect(fill=f4_strips[i], colour=NA), strip.text=element_text(face="bold"), plot.margin=margin(2,2,2,2)) + theme(axis.text.x=element_text(angle=45, hjust=1))
f4_F <- wrap_plots(lapply(1:4, f4_make_F), ncol=4) + plot_annotation(caption="Exploratory cell-level tests; one biological sample per condition")
write.csv(f4_stats, file.path(f4_work, "Figure4F_analysis_stats.csv"), row.names=FALSE)
ggsave(file.path(f4_work, "Figure4E_analysis.png"), f4_E, width=8, height=6, dpi=300, bg="white")
ggsave(file.path(f4_work, "Figure4F_analysis.png"), f4_F, width=10, height=3.5, dpi=300, bg="white")
ggsave(file.path(f4_work, "Figure4E_analysis.pdf"), f4_E, width=8, height=6, bg="white")
ggsave(file.path(f4_work, "Figure4F_analysis.pdf"), f4_F, width=10, height=3.5, bg="white")
}
# Usage: source this file, then call run_figure4ef(input_rds, gmt_file, out_dir).
# The output directory must not exist; its parent must already exist.
# Cell-level tests are exploratory: one biological sample per condition.