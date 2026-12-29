# Figure 2F: draw the saved GA focused layout by group.
# The coordinates are read from CSV, not recomputed.
# Usage: Rscript Figure2_F_saved_layout.R INPUT.csv OUTPUT.pdf
# INPUT is Reference_GA_Focused_Embedding.csv; see README_F.md.
# This group plot is a preview, not the manually edited panel.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("Give input CSV and output PDF.")
if (file.exists(args[2])) stop("Output exists; choose a new name.")
d <- read.csv(args[1], check.names = FALSE, stringsAsFactors = FALSE)
required <- c("cell", "UMAP1", "UMAP2", "group")
# Check that each cell has one valid coordinate pair and group.
if (!all(required %in% names(d))) stop("Missing required columns.")
if (anyNA(d[required]) || anyDuplicated(d$cell)) stop("Missing or duplicate cells.")
if (!is.numeric(d$UMAP1) || !is.numeric(d$UMAP2)) stop("Coordinates must be numeric.")
if (any(!is.finite(d$UMAP1)) || any(!is.finite(d$UMAP2))) stop("Coordinates must be finite.")
if (any(!nzchar(d$cell)) || any(!nzchar(d$group))) stop("Empty cell ID or group.")

# Use the stored coordinates directly. No PCA or UMAP is run here.
groups <- sort(unique(d$group))
cols <- c(Adult_ESI1 = "#5C9DB0", Pediatric_donor2 = "#CE6479")
if (!all(groups %in% names(cols))) stop("Unexpected group; update colors.")
pdf(args[2], width = 7, height = 6)
plot(d$UMAP1, d$UMAP2, col = cols[d$group], pch = 16, cex = 0.45,
     xlab = "UMAP1", ylab = "UMAP2", asp = 1)
labels <- c(Adult_ESI1 = "Adult", Pediatric_donor2 = "Pediatric")
legend("topright", legend = labels[groups], col = cols[groups], pch = 16, bty = "n")
dev.off()
message("Plotted ", nrow(d), " cells from saved coordinates.")
