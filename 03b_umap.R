# 03b_umap.R
# UMAP of the nine Ewing sarcoma lines, coloured by fusion group (left) and by cell line (right). Needs the Seurat object (loads it), so it is
# separate from 03_figures.R. Needs cell_groups.csv from 01 (columns cell, cell_line, group) in output_dir. Writes figures/Fig_UMAP_groups_lines.pdf/.png.

source("config.R")
suppressPackageStartupMessages(library(Seurat))
reduction_name <- NULL          # e.g. "umap" or "umap.rna"; NULL = first reduction whose name contains "umap"
RED <- "#B2182B"; BLUE <- "#2166AC"
fig_dir <- file.path(output_dir, "figures"); dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

obj <- readRDS(file.path(data_dir, all_parents_file))
reds <- Reductions(obj)
if (is.null(reduction_name)) reduction_name <- grep("umap", reds, ignore.case = TRUE, value = TRUE)[1]
if (is.na(reduction_name)) stop("No UMAP reduction in the object. Reductions present: ", paste(reds, collapse = ", "))
emb <- Embeddings(obj, reduction_name)[, 1:2]; rm(obj); invisible(gc())

cg <- read.csv(find_file("cell_groups.csv"), stringsAsFactors = FALSE)
cg <- cg[cg$cell %in% rownames(emb) & cg$cell_line %in% ews_lines, ]
emb <- emb[cg$cell, , drop = FALSE]
cat("Cells plotted:", nrow(cg), "of", length(unique(cg$cell)), "in cell_groups.csv\n")

oki <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7", "#999999", "#7F00FF")   # colour-blind-safe set, one per line
line_col <- setNames(oki[seq_along(ews_lines)], ews_lines)
grp_col <- ifelse(cg$group == "high", RED, ifelse(cg$group == "low", BLUE, "#D9D9D9"))
ord <- order(cg$group %in% c("high", "low"))            # grey (unused) cells first, so fusion-high / fusion-low sit on top

draw_umap <- function() {
  op <- par(mfrow = c(1, 2), mar = c(3, 3, 3, 1), mgp = c(1.2, 0.4, 0)); on.exit(par(op))
  plot(emb[ord, 1], emb[ord, 2], col = grp_col[ord], pch = 16, cex = 0.25, axes = FALSE, xlab = "UMAP 1", ylab = "UMAP 2", main = "Fusion group within each line", font.main = 1, cex.main = 1)
  box(bty = "l"); legend("topright", bty = "n", pch = 16, col = c(RED, BLUE, "#D9D9D9"), legend = c("fusion-high", "fusion-low", "not used"), pt.cex = 1.2, cex = 0.8)
  plot(emb[, 1], emb[, 2], col = line_col[cg$cell_line], pch = 16, cex = 0.25, axes = FALSE, xlab = "UMAP 1", ylab = "UMAP 2", main = "Cell line", font.main = 1, cex.main = 1)
  box(bty = "l")
  for (l in ews_lines) { i <- cg$cell_line == l; if (any(i)) text(median(emb[i, 1]), median(emb[i, 2]), l, cex = 0.7, font = 2) }
}
for (ext in c("pdf", "png")) {
  f <- file.path(fig_dir, paste0("Fig_UMAP_groups_lines.", ext))
  if (ext == "pdf") pdf(f, width = 11, height = 5.2) else png(f, width = 11, height = 5.2, units = "in", res = 200)
  draw_umap(); dev.off()
}
cat("Saved Fig_UMAP_groups_lines.pdf/.png in", fig_dir, "\n")
