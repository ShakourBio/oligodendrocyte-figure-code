# Reconstructed Figure 4C from the scored major-cell object; not the original plot code.
# ACTIVITY data and SCT data for MOG, sample, and WNN coordinates were exported into the CSV.
# Bins are computed from the included MOG values.
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(patchwork))
work <- "."
d <- read.csv(file.path(work, "inputs", "Figure4C_reconstructed_data_from_major_scores.csv"))
stopifnot(nrow(d)==4391, !anyDuplicated(d$cell), all(d$sample %in% c("Ctrl", "ESI1")), !anyNA(d))
# Equal values share the lowest possible empirical rank; ties can make bins unequal.
decile <- function(x) pmax(1, pmin(10, ceiling(10 * rank(x, ties.method="min") / length(x))))
d$activity_bin <- decile(d$activity)
d$RNA_bin <- decile(d$RNA)
set.seed(4)
d <- d[sample(nrow(d)), ]
base <- theme_void() + theme(plot.title=element_text(hjust=.5, face="bold", size=10), legend.title=element_text(size=7), legend.text=element_text(size=6), plot.margin=margin(2,2,2,2))
tr <- ggplot(d, aes(x, y, color=sample)) + geom_point(size=.35) + coord_equal() + scale_color_manual(values=c(Ctrl="#F8766D", ESI1="#00BFC4"), name=NULL) + ggtitle("Treatment") + base
act <- ggplot(d[order(d$activity_bin), ], aes(x, y, color=activity_bin)) + geom_point(size=.35) + coord_equal() + scale_color_gradient(low="#EEEEEE", high="#D60000", limits=c(1,10), breaks=c(1,10), labels=c("Decile 1", "Decile 10"), name="Decile") + ggtitle("MOG_Activity") + base
rna <- ggplot(d[order(d$RNA_bin), ], aes(x, y, color=RNA_bin)) + geom_point(size=.35) + coord_equal() + scale_color_gradient(low="#EEEEEE", high="#D60000", limits=c(1,10), breaks=c(1,10), labels=c("Decile 1", "Decile 10"), name="Decile") + ggtitle("MOG_RNA") + base
panel <- (tr + act) / (rna + plot_spacer())
ggsave(file.path(work, "Figure4C_reconstructed.png"), panel, width=7, height=6, dpi=300, bg="white")
ggsave(file.path(work, "Figure4C_reconstructed.pdf"), panel, width=7, height=6, bg="white")
print(panel)
