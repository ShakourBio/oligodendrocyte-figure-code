# Reconstructed Figure 4 E/F plots from saved scores, bins and embedding.# New plotting code; not the original scoring or plotting source.
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(patchwork))
f4_work <- "."
f4_vis <- file.path(f4_work, "inputs")
f4_cells <- read.csv(gzfile(file.path(f4_vis, "cells.csv.gz")), check.names=FALSE)
f4_emb <- read.csv(file.path(f4_vis, "Figure4EF_wnn_umap_from_major_scores.csv"))
f4_bins <- read.csv(gzfile(file.path(f4_vis, "Cell_bins.csv.gz")))
f4_key <- read.csv(file.path(f4_vis, "Bin_key.csv"))
stopifnot(!anyDuplicated(f4_cells$cell), identical(f4_cells$cell, f4_emb$cell))
f4_A <- c("A_Age", "A_Myelin", "A_Immune", "A_Stress")
f4_Z <- c("Z_Age", "Z_Myelin", "Z_Immune", "Z_Stress")
f4_labels <- c("Age", "Myelination related", "Immune", "Stress/death")
f4_strips <- c("white", "#DFC9DF", "#8EBFE8", "#FFFF00")
f4_e <- f4_bins[f4_bins$feature %in% f4_A, ]
f4_index <- match(f4_e$cell, f4_cells$cell)
stopifnot(nrow(f4_e)==4*nrow(f4_cells), !anyNA(f4_index), identical(as.character(f4_e$sample), as.character(f4_cells$sample[f4_index])))
stopifnot(all(vapply(f4_A, function(n) { b <- f4_e[f4_e$feature==n, ]; isTRUE(all.equal(b$score, f4_cells[[n]][match(b$cell, f4_cells$cell)], check.attributes=FALSE)) }, logical(1))))
f4_e$x <- f4_emb$wnnumap_1[f4_index]
f4_e$y <- f4_emb$wnnumap_2[f4_index]
f4_e$decile <- factor(f4_e$decile, levels=paste0("D", 1:10))
f4_k <- f4_key[f4_key$feature=="A_Age" & f4_key$bin_type=="Decile", ]
f4_colors <- setNames(f4_k$color, f4_k$bin)
stopifnot(length(f4_colors)==10, !anyNA(f4_e$decile), !anyNA(f4_e$x), !anyNA(f4_e$y))
# E: use saved joint Ctrl/ESI1 deciles and sample outlines.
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
  facet_wrap(~signature) + labs(x=NULL, y=if(i==1) "Signature gene activity score" else NULL) +
  theme_classic(base_size=9) + theme(strip.background=element_rect(fill=f4_strips[i], colour=NA), strip.text=element_text(face="bold"), plot.margin=margin(2,2,2,2)) + theme(axis.text.x=element_text(angle=45, hjust=1))
f4_F <- wrap_plots(lapply(1:4, f4_make_F), ncol=4)
write.csv(f4_stats, file.path(f4_work, "Figure4F_reconstructed_stats.csv"), row.names=FALSE)
ggsave(file.path(f4_work, "Figure4E_reconstructed.png"), f4_E, width=8, height=6, dpi=300, bg="white")
ggsave(file.path(f4_work, "Figure4F_reconstructed.png"), f4_F, width=10, height=3.5, dpi=300, bg="white")
ggsave(file.path(f4_work, "Figure4E_reconstructed.pdf"), f4_E, width=8, height=6, bg="white")
ggsave(file.path(f4_work, "Figure4F_reconstructed.pdf"), f4_F, width=10, height=3.5, bg="white")
