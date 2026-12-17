# 03_figures.R
# Figures from the saved tables (this script doesn't use the Seurat object).
#
#   Part A  Differential expression and pathways
#             Fig4A  heatmap of the top genes per genotype group, with the knockdown column
#             Fig4B  ChEA3 network: top transcription factors for the genes LOWER in fusion-high cells, and the genes they share
#             Fig4C  Hallmark GSEA, normalised enrichment score per scope
#             Fig4D  top GO:BP terms (over-representation) for the all-lines higher / lower gene lists
#   Part B  Oncoplot (Fig 2): ONE figure, fusion-high vs fusion-low contrast. Genotype rows, the 8 score genes, the top 10 candidates of each
#             state from target_candidates_ranked.csv (evidence points, then rank), per-line motif rows; cell lines clustered on the
#             8 score genes only; knockdown columns on the right. (The state-only "high" / "low" and gene-set oncoplots are still in the
#             code: set states / make_geneset_oncoplots below to bring them back.)
#   Part C  Other report figures
#             Fig1   fusion score, shNS vs shFLI1, per knockdown line
#             Fig3   pooled fusion-high vs low log2FC against knockdown log2FC (concordance)
#             Fig5   tumour replication of the three-point candidates
#             FigTEAD   TEAD1-4: RNA and motif activity per line
#             FigTRPM4_TEAD1   TRPM4 and TEAD1 per cell line and per primary-tumour sample
#


source("config.R")
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(grid) })
for (p in c("ComplexHeatmap", "circlize")) if (!requireNamespace(p, quietly = TRUE))
  stop(p, " is not installed. Run: install.packages('BiocManager'); BiocManager::install('ComplexHeatmap')  (circlize comes with it)")
suppressPackageStartupMessages({ library(ComplexHeatmap); library(circlize) })

make_partA   <- TRUE
make_oncoplots <- TRUE
make_extra     <- TRUE     # Part C
chea3_lower_file <- "Integrated_meanRank_allLinesLower.tsv"    # ChEA3 download for the all-lines LOWER list (Fig4B)
net_n_tf <- 10; net_min_share <- 6                             # Fig4B: top factors shown; a gene needs >= this many of them to be drawn
hm_sets <- c("TP53_mutant", "CDKN2A_loss", "STAG2_altered")    # Fig4A columns
hm_n_each <- 10                                                # genes per direction per group in Fig4A
fig_dir <- file.path(output_dir, "figures")     # every figure and figure-value table written by this script goes here
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
RED <- "#B2182B"; BLUE <- "#2166AC"
save_fig <- function(name, w, h, expr) {                       # writes pdf + png from the same drawing code
  ex <- substitute(expr); env <- parent.frame()                # expr must be evaluated once per device (a promise is evaluated only once)
  for (ext in c("pdf", "png")) {
    f <- file.path(fig_dir, paste0(name, ".", ext))
    if (ext == "pdf") pdf(f, width = w, height = h) else png(f, width = w, height = h, units = "in", res = 200)
    tryCatch(eval(ex, env), finally = dev.off())
  }
  cat("Saved", name, "(.pdf/.png)\n")
}
read_out <- function(f, required = TRUE) { p <- find_file(f, required); if (is.na(p)) NULL else read.csv(p, stringsAsFactors = FALSE, check.names = FALSE) }

## =============================================================================================================================
## PART A. DE and pathway figures
## =============================================================================================================================
if (make_partA) {

## ---- Fig4A: top genes per genotype group + knockdown ----------------------------------------------------------------------
try({
  gs <- read_out("group_significant_genes.csv")
  p <- gs %>% filter(set %in% hm_sets, !noncoding, !(gene %in% markers8))
  # rule: significant in the group, same direction in every line that group has (and the group has >= 2 lines), biggest |log2FC| first
  sel <- p %>% filter(n_lines >= 2, lines_same_sign == n_lines)
  pick <- bind_rows(lapply(hm_sets, function(s) bind_rows(lapply(c(1, -1), function(sg)
    sel %>% filter(set == s, sign(log2FC) == sg) %>% arrange(desc(abs(log2FC))) %>% head(hm_n_each) %>% mutate(sg = sg))))) %>%
    distinct(gene, .keep_all = TRUE) %>% mutate(si = match(set, hm_sets)) %>% arrange(si, desc(sg))
  M <- sapply(hm_sets, function(s) { q <- p %>% filter(set == s) %>% distinct(gene, .keep_all = TRUE); q$log2FC[match(pick$gene, q$gene)] })
  kd <- p %>% filter(!is.na(kd_log2FC)) %>% distinct(gene, .keep_all = TRUE)
  M <- cbind(M, knockdown = kd$kd_log2FC[match(pick$gene, kd$gene)]); rownames(M) <- pick$gene
  blk <- factor(paste0(sub("_", " ", pick$set), ifelse(pick$sg > 0, ": higher", ": lower")),
                levels = unique(paste0(sub("_", " ", pick$set), ifelse(pick$sg > 0, ": higher", ": lower"))))
  write.csv(data.frame(gene = rownames(M), block = blk, M, check.names = FALSE), file.path(fig_dir, "Fig4A_heatmap_values.csv"), row.names = FALSE)
  col_fc <- colorRamp2(c(-2.5, 0, 2.5), c(BLUE, "white", RED))
  ht <- Heatmap(M, name = "log2FC", col = col_fc, na_col = "#ECEAE4", cluster_rows = FALSE, cluster_columns = FALSE,
                row_split = blk, row_title_rot = 0, row_title_gp = gpar(fontsize = 8, fontface = "bold"),
                column_split = factor(c(rep("Genotype group", length(hm_sets)), "Knockdown"), levels = c("Genotype group", "Knockdown")),
                column_labels = c(sub("_", "\n", hm_sets), "shNS vs\nshFLI1"), column_names_rot = 0, column_names_centered = TRUE,
                row_names_gp = gpar(fontsize = 7), column_names_gp = gpar(fontsize = 9), rect_gp = gpar(col = "white", lwd = 0.5),
                column_title = "Top genes by genotype group\n(log2FC, fusion-high vs low; grey = not significant)",
                column_title_gp = gpar(fontsize = 10, fontface = "bold"),
                heatmap_legend_param = list(title = "log2FC\n(red: higher in\nfusion-high)"))
  save_fig("Fig4A_DEG_heatmap", 6.5, 9, draw(ht))
}, silent = FALSE)

## ---- Fig4B: ChEA3 network (factors in the middle ring, the genes they share on the outside ring) -----------------------------
try({
  f <- find_file(chea3_lower_file, required = FALSE)
  if (is.na(f)) stop("ChEA3 table '", chea3_lower_file, "' not found in output_dir/data_dir. Put the ChEA3 download there (or edit chea3_lower_file).")
  t <- read.delim(f, check.names = FALSE, stringsAsFactors = FALSE); t$Rank <- as.integer(t$Rank)
  t <- head(t[order(t$Rank), ], net_n_tf)
  gt <- list()
  for (i in seq_len(nrow(t))) for (g in setdiff(unique(trimws(strsplit(as.character(t$Overlapping_Genes[i]), ",")[[1]])), c("", markers8)))
    gt[[g]] <- c(gt[[g]], t$TF[i])
  keep <- gt[lengths(gt) >= net_min_share]
  if (!length(keep)) stop("No gene is shared by ", net_min_share, " or more of the top ", net_n_tf, " factors; lower net_min_share.")
  tfs <- t$TF; ang_tf <- setNames(2 * pi * (seq_along(tfs) - 1) / length(tfs) + pi / 2, tfs)
  cmean <- function(v) atan2(mean(sin(ang_tf[v])), mean(cos(ang_tf[v])))
  gl <- names(keep)[order(sapply(keep, cmean) %% (2 * pi), -lengths(keep))]
  ang_g <- setNames(2 * pi * (seq_along(gl) - 1) / length(gl) + pi / 2, gl)
  R1 <- 1; R2 <- 2.45
  save_fig("Fig4B_ChEA3_network", 9, 9, {
    par(mar = c(0.5, 0.5, 3, 0.5)); plot(NA, xlim = c(-3.3, 3.3), ylim = c(-3.1, 3.1), asp = 1, axes = FALSE, xlab = "", ylab = "")
    for (g in gl) for (tf in keep[[g]]) segments(R1 * cos(ang_tf[tf]), R1 * sin(ang_tf[tf]), R2 * cos(ang_g[g]), R2 * sin(ang_g[g]), col = "#CFCBC1", lwd = 0.7)
    for (g in gl) { x <- R2 * cos(ang_g[g]); y <- R2 * sin(ang_g[g]); points(x, y, pch = 16, cex = 0.8 + 0.18 * length(keep[[g]]), col = "#8A939C")
      deg <- (ang_g[g] * 180 / pi) %% 360; flip <- deg > 90 && deg < 270
      text(x * 1.06, y * 1.06, g, srt = deg + if (flip) 180 else 0, adj = if (flip) c(1, 0.5) else c(0, 0.5), cex = 0.6, xpd = NA) }
    for (tf in tfs) { points(R1 * cos(ang_tf[tf]), R1 * sin(ang_tf[tf]), pch = 16, cex = 7.5, col = BLUE)
      text(R1 * cos(ang_tf[tf]), R1 * sin(ang_tf[tf]), tf, col = "white", font = 2, cex = 0.62) }
    title(main = paste0("ChEA3: top ", net_n_tf, " factors for genes lower in fusion-high cells (all lines)"),
          sub = paste0("Genes shown are shared by ", net_min_share, "+ of the ", net_n_tf, " factors (", length(gl), " genes). Score genes excluded."), cex.main = 1, cex.sub = 0.8)
  })
}, silent = FALSE)

## ---- Fig4C: Hallmark GSEA across scopes ------------------------------------------------------------------------------------------
try({
  gsea <- read_out("enrichment_gsea.csv")
  h <- gsea %>% filter(grepl("^Hallmark\\|", pathway)) %>% mutate(term = sub("^HALLMARK_", "", sub("^Hallmark\\|", "", pathway)))
  keep_terms <- unique(h$term[h$padj < 0.05])
  if (!length(keep_terms)) stop("No Hallmark set has padj < 0.05 in any scope.")
  sc <- intersect(names(scopes), unique(h$scope))
  NES <- sapply(sc, function(s) h$NES[h$scope == s][match(keep_terms, h$term[h$scope == s])]); rownames(NES) <- keep_terms
  PA  <- sapply(sc, function(s) h$padj[h$scope == s][match(keep_terms, h$term[h$scope == s])]); rownames(PA) <- keep_terms
  ord <- order(NES[, "AllLines"], decreasing = TRUE, na.last = TRUE); NES <- NES[ord, , drop = FALSE]; PA <- PA[ord, , drop = FALSE]
  lim <- max(abs(NES), na.rm = TRUE)
  ht <- Heatmap(NES, name = "NES", col = colorRamp2(c(-lim, 0, lim), c(BLUE, "white", RED)), na_col = "#ECEAE4",
                cluster_rows = FALSE, cluster_columns = FALSE, row_names_side = "left", row_names_gp = gpar(fontsize = 8),
                column_names_gp = gpar(fontsize = 9), column_names_rot = 45, rect_gp = gpar(col = "white"),
                cell_fun = function(j, i, x, y, w, h, fill) if (!is.na(PA[i, j]) && PA[i, j] < 0.05) grid.text("*", x, y, gp = gpar(fontsize = 11)),
                column_title = "Hallmark GSEA, fusion-high vs fusion-low (red: higher in fusion-high; * = adj p < 0.05)",
                column_title_gp = gpar(fontsize = 10, fontface = "bold"), heatmap_legend_param = list(title = "NES"))
  save_fig("Fig4C_hallmark_GSEA", 7.5, max(4, 0.25 * length(keep_terms) + 2), draw(ht, padding = unit(c(2, 2, 2, 25), "mm")))
  write.csv(data.frame(term = rownames(NES), NES, check.names = FALSE), file.path(fig_dir, "Fig4C_hallmark_NES.csv"), row.names = FALSE)
}, silent = FALSE)

## ---- Fig4D: top GO:BP terms (ORA), all-lines higher and lower lists ---------------------------------------------------------------
try({
  ora <- read_out("enrichment_ora.csv")
  go <- ora %>% filter(scope == "AllLines", grepl("^GO_BP\\|", pathway), padj < 0.05) %>%
    mutate(term = tolower(gsub("_", " ", sub("^GOBP_", "", sub("^GO_BP\\|", "", pathway)))), logp = -log10(padj)) %>%
    group_by(direction) %>% slice_max(logp, n = 10, with_ties = FALSE) %>% ungroup()
  if (!nrow(go)) stop("No GO:BP term with padj < 0.05 for AllLines.")
  save_fig("Fig4D_GOBP_top_terms", 12, 6, {
    op <- par(mfrow = c(1, 2), mar = c(4, 1, 3, 1), oma = c(0, 0, 0, 0))
    for (dr in c("higher", "lower")) {
      g <- go %>% filter(direction == dr) %>% arrange(logp); if (!nrow(g)) { plot.new(); next }
      xl <- c(0, max(g$logp) * 1.05); bp <- barplot(g$logp, horiz = TRUE, col = adjustcolor(if (dr == "higher") RED else BLUE, 0.35), border = NA, xlim = xl, axes = FALSE, space = 0.3)
      axis(1); mtext("-log10 adj p", side = 1, line = 2.3, cex = 0.8)
      text(0, bp, strtrim(g$term, 75), adj = c(0, 0.5), cex = 0.62, col = "black", pos = 4, offset = 0.2)
      title(main = paste0("Genes ", dr, " in fusion-high cells (all lines)"), cex.main = 0.9)
    }
    par(op)
  })
}, silent = FALSE)
}  # end Part A

## =============================================================================================================================
## PART B. Oncoplots (ported from EwS_genotype_oncoplot_v3.R; reads the new 01 outputs)
## =============================================================================================================================
if (make_oncoplots) {

add_cells       <- TRUE    # stacked bar: fusion-high / fusion-low / not-used cells per line
add_gene_counts <- TRUE    # genes higher / lower with fusion per line
add_markers     <- TRUE    # the 8 score genes (a consistency check: they define the groups)
add_motifs      <- TRUE    # motif rows (needs the 02 outputs)
add_keygenes    <- TRUE    # key genes: key_genes_user in config.R + genes picked by rule (used when use_evidence is FALSE)
use_evidence    <- TRUE    # gene rows = top evid_n candidates of each state from the ranked evidence table (replaces the key / picked genes)
evid_file       <- "target_candidates_ranked.csv"; evid_n <- 10
states          <- c("all")     # one oncoplot. Add "high" and "low" for the state-only profiles
cluster_lines   <- TRUE
# the lines are clustered on the 8 marker genes only (6 activated, 2 repressed); key genes, counts, genotype and motifs are not used
make_geneset_oncoplots <- FALSE # two extra "all" oncoplots: top genes higher in fusion-high cells / higher in fusion-low cells (needs dirgenes_by_line.csv from 01)
add_knockdown_cols <- TRUE      # "all" figure only: four extra columns with RNA log2FC (shNS vs shFLI1) from the knockdown object
geno_row_mm <- 3                # height of each genotype row; same as the expression rows (simple_anno_size = 3 mm)
z_clip <- 2
lfc_min <- fc_cut; padj_max <- padj_cut
min_lines_same <- 7; n_motifs_each <- 6; motif_fdr <- 0.05; control_pattern <- "FLI1"
motif_clip <- 0.6
fig_w <- 11; fig_h <- 9.5
scheme_use <- "phasematched"
lines_all <- ews_lines
not_in_depmap <- c("A4573", "PDX305")

## ---- genotype blocks (as in the first version) --------------------------------------------------------------------------
blocks <- list("TP53" = "TP53", "CDKN2A" = "CDKN2A", "STAG2" = "STAG2")
block_cols <- c("TP53" = "#B2182B", "CDKN2A" = "#2166AC", "STAG2" = "#7B3294", "Fusion" = "#1B7837",
                "p53 pathway" = "#B2182B", "CDKN2A / RB axis" = "#2166AC", "Cohesin" = "#7B3294")
show_fusion_row <- FALSE
if (show_fusion_row) blocks[["Fusion"]] <- "EWSR1::FLI1"

manual_calls <- bind_rows(
  data.frame(line = lines_all, gene = "EWSR1::FLI1", type = "fusion"),
  data.frame(line = "A4573", gene = "STAG2", type = "literature_unverified"))

cb <- read_out("cells_by_line.csv"); cb <- cb[match(lines_all, cb$cell_line), ]
cells_per_line <- setNames(cb$n_total, cb$cell_line)
cells_hl <- data.frame(cell_line = cb$cell_line, n_high = cb$n_high, n_low = cb$n_low)
kdl <- read_out("DE_knockdown_per_line.csv", required = FALSE)
knockdown_lines <- if (!is.null(kdl)) intersect(lines_all, unique(kdl$line)) else c("A673", "CHLA10", "PDX305", "TC71")

## knockdown cell counts (shNS / shFLI1 per line, from knockdown_score_check.csv) and significant-gene counts (same cutoffs as the nine lines)
kd_cells <- NULL; kd_genes <- NULL
ksc <- read_out("knockdown_score_check.csv", required = FALSE)
if (!is.null(ksc) && all(c(kd_cond_col, kd_line_col, "n") %in% colnames(ksc))) {
  ksc$ln <- sub(kd_line_strip, "", as.character(ksc[[kd_line_col]]))
  kd_cells <- data.frame(line = unique(ksc$ln))
  kd_cells$ctrl <- vapply(kd_cells$line, function(l) sum(ksc$n[ksc$ln == l & ksc[[kd_cond_col]] == kd_ctrl]), numeric(1))
  kd_cells$trt  <- vapply(kd_cells$line, function(l) sum(ksc$n[ksc$ln == l & ksc[[kd_cond_col]] == kd_trt]), numeric(1))
}
if (!is.null(kdl)) {
  ks <- kdl[!is.na(kdl$p_val_adj) & kdl$p_val_adj < padj_max & abs(kdl$avg_log2FC) > lfc_min & !is_noncoding(kdl$gene) & !(kdl$gene %in% markers8), ]
  kd_genes <- data.frame(line = knockdown_lines,
                         up   = vapply(knockdown_lines, function(l) sum(ks$avg_log2FC[ks$line == l] > 0), numeric(1)),
                         down = vapply(knockdown_lines, function(l) sum(ks$avg_log2FC[ks$line == l] < 0), numeric(1)))
}

## ---- 1. genotype calls (unchanged logic) ---------------------------------------------------------------------------------
mut <- read.csv(find_file("depmap_ewing_mutations_raw.csv"), stringsAsFactors = FALSE)
classify <- function(vi) ifelse(grepl("frameshift|stop_gained|splice|start_lost|stop_lost", vi), "truncating",
                         ifelse(grepl("missense", vi), "missense",
                         ifelse(grepl("inframe|protein_altering", vi), "inframe", "other")))
calls_mut <- mut %>% transmute(line, gene = HugoSymbol, type = classify(VariantInfo)) %>% distinct(line, gene, type)
gs <- read.csv(find_file("depmap_ewing_genotype_summary.csv"), stringsAsFactors = FALSE)
calls_cn <- gs %>% filter(grepl("deep loss", cn_call) | status == "deep loss") %>% transmute(line, gene, type = "deep_loss")
genes_plot <- unlist(blocks, use.names = FALSE)
calls <- bind_rows(calls_mut, calls_cn, manual_calls) %>% filter(gene %in% genes_plot, line %in% lines_all) %>% distinct()
unk <- expand.grid(line = not_in_depmap, gene = setdiff(genes_plot, "EWSR1::FLI1"), stringsAsFactors = FALSE) %>%
  anti_join(calls %>% select(line, gene), by = c("line", "gene")) %>% mutate(type = "not_in_DepMap")
calls <- bind_rows(calls, unk)
mat <- matrix("", nrow = length(genes_plot), ncol = length(lines_all), dimnames = list(genes_plot, lines_all))
for (i in seq_len(nrow(calls))) {
  cur <- mat[calls$gene[i], calls$line[i]]
  mat[calls$gene[i], calls$line[i]] <- if (nzchar(cur)) paste(cur, calls$type[i], sep = ";") else calls$type[i]
}
row_block <- factor(rep(names(blocks), lengths(blocks)), levels = names(blocks))
altered_types <- c("truncating", "missense", "inframe", "other", "deep_loss", "fusion")
callable <- setdiff(lines_all, not_in_depmap)
gene_n <- vapply(rownames(mat), function(g) {
  use <- if (g == "EWSR1::FLI1") lines_all else callable
  sum(vapply(strsplit(mat[g, use], ";"), function(t) any(t %in% altered_types), logical(1))) }, numeric(1))
gene_N <- vapply(rownames(mat), function(g) if (g == "EWSR1::FLI1") length(lines_all) else length(callable), numeric(1))
frac_lab <- setNames(paste0(gene_n, "/", gene_N), rownames(mat))
pad <- function(s) gsub("\n", "  \n  ", paste0("  ", s, "  "))
row_labels <- vapply(names(blocks), function(b) { g <- blocks[[b]]
  if (length(g) == 1) paste0(g, " ", frac_lab[[g]]) else b }, character(1))      # one line, same size as the expression-row labels
show_gene_names <- any(lengths(blocks) > 1)
if (show_gene_names) rownames(mat) <- paste0(rownames(mat), " (", frac_lab, ")")



## ---- per-line data ----------------------------------------------------------------------------------------------------------------
perline_file <- find_file("motif_fusion_perline_all.csv", required = FALSE)
pl <- if (!is.na(perline_file)) read.csv(perline_file, stringsAsFactors = FALSE) else NULL
if (is.null(pl)) message("motif_fusion_perline_all.csv not found (made by 02_atac_analysis.R): motif rows skipped.")

## genes: markers + key genes, one row per gene, lines in rows
kg_file <- find_file("keygenes_by_line.csv", required = FALSE)
kg <- if (!is.na(kg_file)) read.csv(kg_file, stringsAsFactors = FALSE) else NULL
if (is.null(kg)) message("keygenes_by_line.csv not found (made by 01_rna_de_enrichment.R section 8): marker and key-gene rows skipped.")
dg_file <- find_file("dirgenes_by_line.csv", required = FALSE)      # top genes per direction (made by 01 section 8)
dg <- if (!is.na(dg_file)) read.csv(dg_file, stringsAsFactors = FALSE) else NULL
ev_hi_genes <- character(0); ev_lo_genes <- character(0)
if (use_evidence) {
  ev_path <- find_file(evid_file, required = FALSE)
  if (is.na(ev_path)) { message(evid_file, " not found in output_dir/data_dir: the oncoplot falls back to the key / picked genes."); use_evidence <- FALSE
  } else {
    ev_tab <- read.csv(ev_path, stringsAsFactors = FALSE, check.names = FALSE)
    ev_tab <- ev_tab[order(ev_tab$rank), ]                                         # the file is already ranked: evidence points, then the script-04 tie-breaks
    ev_tab <- ev_tab[!(ev_tab$gene %in% markers8) & !is_noncoding(ev_tab$gene), ]
    ev_hi_genes <- head(ev_tab$gene[ev_tab$direction == "higher_with_fusion"], evid_n)
    ev_lo_genes <- head(ev_tab$gene[ev_tab$direction == "lower_with_fusion"], evid_n)
    write.csv(ev_tab[ev_tab$gene %in% c(ev_hi_genes, ev_lo_genes), intersect(c("rank", "gene", "direction", "evidence_points", "log2FC_all", "kd_log2FC"), colnames(ev_tab))],
              file.path(fig_dir, "oncoplot_evidence_genes.csv"), row.names = FALSE)
    writeLines(paste0("key_genes_user <- c(", paste0('"', unique(c(key_genes_user, ev_hi_genes, ev_lo_genes, "TEAD1", "TEAD2", "TEAD3", "TEAD4")), '"', collapse = ", "), ")"),
               file.path(fig_dir, "evidence_genes_for_config.txt"))
    cat("\nOncoplot gene rows (evidence table, top ", evid_n, " per state)\n  fusion-high: ", paste(ev_hi_genes, collapse = ", "),
        "\n  fusion-low:  ", paste(ev_lo_genes, collapse = ", "), "\n", sep = "")
  }
}
kg_wide <- function(genes, value) {       # lines x genes data frame of `value` from keygenes_by_line.csv, columns in the order of `genes` (genes not in the file are left out)
  genes <- genes[genes %in% kg$gene]
  g <- kg %>% filter(gene %in% genes, cell_line %in% lines_all) %>% distinct(cell_line, gene, .keep_all = TRUE)
  w <- g %>% select(cell_line, gene, v = all_of(value)) %>% pivot_wider(names_from = gene, values_from = v)
  w <- as.data.frame(w[match(lines_all, w$cell_line), genes, drop = FALSE]); rownames(w) <- lines_all; w
}
mk_genes <- if (!is.null(kg)) unique(kg$gene[grepl("^marker", kg$role)]) else character(0)
role_levels <- c("marker_activated", "marker_repressed", "user", "auto_higher", "auto_lower", "dir_higher", "dir_lower")
role_tag <- c(marker_activated = " (act)", marker_repressed = " (rep)", user = " (key)", auto_higher = " (higher)", auto_lower = " (lower)", dir_higher = " (higher)", dir_lower = " (lower)")
gene_wide <- function(roles, value, data = kg) {          # lines x genes data frame of `value`, genes ordered by role
  g <- data %>% filter(role %in% roles, cell_line %in% lines_all)
  if (!nrow(g)) return(NULL)
  g$label <- paste0(g$gene, role_tag[g$role])
  ord <- g %>% distinct(label, role, gene) %>% arrange(match(role, role_levels), gene)
  w <- g %>% select(cell_line, label, v = all_of(value)) %>% pivot_wider(names_from = label, values_from = v)
  w <- as.data.frame(w[match(lines_all, w$cell_line), ord$label, drop = FALSE]); rownames(w) <- lines_all; w
}

gene_counts <- NULL
de_file <- find_file("DE_per_line.csv", required = FALSE)
if (add_gene_counts && !is.na(de_file)) {
  de <- read.csv(de_file, stringsAsFactors = FALSE)
  sigl <- de %>% filter(line %in% lines_all, p_val_adj < padj_max, abs(avg_log2FC) > lfc_min, !is_noncoding(gene), !(gene %in% markers8))
  gene_counts <- data.frame(line = lines_all,
                            up   = vapply(lines_all, function(l) sum(sigl$avg_log2FC[sigl$line == l] > 0), numeric(1)),
                            down = vapply(lines_all, function(l) sum(sigl$avg_log2FC[sigl$line == l] < 0), numeric(1)))
} else if (add_gene_counts) message("DE_per_line.csv not found: per-line gene counts skipped.")

## motifs: chosen by rule from the summary (as in v2), values per state from oncoplot_motif_state_by_line.csv
motif_sel <- NULL
ms_file <- find_file("motif_fusion_summary_all.csv", required = FALSE)
if (add_motifs && !is.na(ms_file) && !is.null(pl)) {
  ms <- read.csv(ms_file, stringsAsFactors = FALSE)
  cand <- ms %>% filter(fdr < motif_fdr, n_lines_same_sign >= min_lines_same)
  pick <- function(x) x %>% group_by(motif_cluster) %>% slice_max(abs(mean_d), n = 1, with_ties = FALSE) %>% ungroup() %>%
    slice_max(abs(mean_d), n = n_motifs_each, with_ties = FALSE)
  neg <- pick(cand %>% filter(mean_d < 0)) %>% arrange(mean_d)
  pos <- pick(cand %>% filter(mean_d > 0)) %>% arrange(desc(mean_d))
  ctrl <- ms %>% filter(grepl(control_pattern, motif)) %>% slice_max(abs(mean_d), n = 1, with_ties = FALSE)
  sel <- unique(c(pos$motif, ctrl$motif, neg$motif))
  dir_of <- setNames(ifelse(ms$mean_d[match(sel, ms$motif)] < 0, "low", "high"), sel)
  lab <- make.unique(paste0(sub("-[0-9]+$", "", sel), ifelse(grepl(control_pattern, sel), "*", ""), " (", dir_of, ")"), sep = " #")
  motif_sel <- data.frame(motif = sel, label = lab)
  write.csv(data.frame(motif = sel, label = lab, mean_d = ms$mean_d[match(sel, ms$motif)], fdr = ms$fdr[match(sel, ms$motif)],
                       lines_same_sign = ms$n_lines_same_sign[match(sel, ms$motif)]),
            file.path(fig_dir, "oncoplot_motifs_shown.csv"), row.names = FALSE)
}
mst_file <- find_file("motif_state_by_line.csv", required = FALSE)
mst <- if (!is.na(mst_file)) read.csv(mst_file, stringsAsFactors = FALSE) else NULL
motif_wide <- function(value) {                 # lines x motifs data frame of `value`, in the order of motif_sel
  w <- pl %>% filter(motif %in% motif_sel$motif, cell_line %in% lines_all) %>% select(cell_line, motif, v = d)
  if (value != "d") w <- mst %>% filter(motif %in% motif_sel$motif, cell_line %in% lines_all) %>% select(cell_line, motif, v = all_of(value))
  w <- w %>% pivot_wider(names_from = motif, values_from = v)
  w <- as.data.frame(w[match(lines_all, w$cell_line), motif_sel$motif, drop = FALSE]); rownames(w) <- lines_all
  colnames(w) <- motif_sel$label; w
}
## ---- 3. drawing helpers ---------------------------------------------------------------------------------------------------------
rect_fn <- function(fill, border = NA, lwd = 1) function(x, y, w, h)
  grid.rect(x, y, w, h, gp = gpar(fill = fill, col = border, lwd = lwd))    # full cell, like the heatmap-style expression rows
alter_fun <- list(
  background = rect_fn("#F0F0F0"), truncating = rect_fn("#B2182B"), missense = rect_fn("#EF8A62"), inframe = rect_fn("#FDB863"),
  other = rect_fn("#999999"), deep_loss = rect_fn("#2166AC"), fusion = rect_fn("#1B7837"),
  literature_unverified = rect_fn("white", border = "#B2182B", lwd = 1.5),
  not_in_DepMap = function(x, y, w, h) { grid.rect(x, y, w, h, gp = gpar(fill = "#BDBDBD", col = NA))
                                         grid.segments(x - w * 0.4, y - h * 0.4, x + w * 0.4, y + h * 0.4, gp = gpar(col = "white", lwd = 1.5)) })
type_labels <- c(truncating = "Truncating (frameshift, nonsense, splice)", missense = "Missense (hotspot)", inframe = "In-frame",
                 other = "Other", deep_loss = "Deep deletion (copy number)", fusion = "EWSR1::FLI1 fusion",
                 literature_unverified = "Reported in literature, not verified", not_in_DepMap = "Line not in DepMap")
present <- intersect(names(type_labels), unique(unlist(strsplit(mat[mat != ""], ";"))))
col_map <- c(truncating = "#B2182B", missense = "#EF8A62", inframe = "#FDB863", other = "#999999", deep_loss = "#2166AC",
             fusion = "#1B7837", literature_unverified = "#B2182B", not_in_DepMap = "#BDBDBD")

row_ha <- function(df, col_fun, title, size = unit(3, "mm"), legend = TRUE) {     # a block of heatmap-style annotation rows, one per column of df
  cols <- setNames(rep(list(col_fun), ncol(df)), colnames(df))
  HeatmapAnnotation(df = df, col = cols, na_col = "#BDBDBD", show_legend = c(legend, rep(FALSE, ncol(df) - 1)),
    annotation_legend_param = if (legend) setNames(list(list(title = title)), colnames(df)[1]) else list(),
    annotation_name_side = "left", annotation_name_gp = gpar(fontsize = 7), simple_anno_size = size, gap = unit(0.4, "mm"))
}
spacer <- function() HeatmapAnnotation(sp = anno_empty(border = FALSE, height = unit(4, "mm")), show_annotation_name = FALSE)

flat_hc <- function(n) {      # a tree with every merge at height 0 (the knockdown columns are not clustered); the tree itself is whited out after drawing
  m <- if (n >= 3) rbind(c(-1, -2), cbind(seq_len(n - 2), -(3:n))) else matrix(c(-1, -2), 1)
  h <- structure(list(merge = m, height = rep(0, n - 1), order = seq_len(n), labels = as.character(seq_len(n)), method = "flat", call = NULL, dist.method = "none"), class = "hclust")
  tryCatch(stats::dendrapply(stats::as.dendrogram(h), function(nd) { attr(nd, "edgePar") <- list(col = "white"); nd }), error = function(e) h)   # white edges = invisible
}

build_plot <- function(state, gene_set = "key") {
  is_all <- state == "all"
  is_set <- gene_set != "key"            # "higher" / "lower": gene rows are the top genes in that direction instead of the key genes
  if (is_set && !is_all) return(invisible())
  if (!is_all && (is.null(kg) || is.null(cells_hl))) { message("State '", state, "' skipped: needs keygenes_by_line.csv and cells_by_line.csv."); return(invisible()) }
  if (is_set && is.null(dg)) { message("Gene-set oncoplot '", gene_set, "' skipped: dirgenes_by_line.csv not found (rerun section 8 of 01_rna_de_enrichment.R)."); return(invisible()) }
  mean_col <- paste0("mean_", state)
  tag_out  <- if (is_set) paste0("genes_", gene_set) else state

  # ---- RNA rows: contrast (log2FC) in "all", state-only expression z-scored across lines in "high"/"low" ----------------------------
  val <- if (is_all) "log2FC_high_vs_low" else mean_col
  prep <- function(df) if (is_all || is.null(df)) df else as.data.frame(lapply(df, zs), row.names = rownames(df), check.names = FALSE)
  mk_df  <- if (!is.null(kg) && add_markers) prep(gene_wide(c("marker_activated", "marker_repressed"), val)) else NULL
  ev_on <- use_evidence && is_all && !is_set && !is.null(kg) && length(c(ev_hi_genes, ev_lo_genes)) > 0
  if (ev_on) {
    ev_miss <- setdiff(c(ev_hi_genes, ev_lo_genes), kg$gene)
    if (length(ev_miss)) stop("These evidence-table genes are not in keygenes_by_line.csv: ", paste(ev_miss, collapse = ", "),
      ". Paste the line in ", file.path(fig_dir, "evidence_genes_for_config.txt"), " over key_genes_user in config.R, rerun section 8 of 01_rna_de_enrichment.R, then rerun this script.", call. = FALSE)
  }
  key_df <- if (ev_on) prep(kg_wide(c(ev_hi_genes, ev_lo_genes), val))
            else if (is_set) prep(gene_wide(if (gene_set == "higher") "dir_higher" else "dir_lower", val, dg))
            else if (!is.null(kg) && add_keygenes) prep(gene_wide(c("user", "auto_higher", "auto_lower"), val)) else NULL

  # ---- clustering of the lines: the 8 marker genes only -------------------------------------------------------------------------------
  feat <- if (!is.null(mk_df)) as.list(mk_df) else list()
  hc <- NULL; Fm <- NULL
  if (cluster_lines && length(feat) >= 2) {
    Fm <- sapply(feat, function(x) zs(as.numeric(x))); rownames(Fm) <- lines_all
    Fm <- Fm[, apply(Fm, 2, function(x) all(is.finite(x)) && sd(x) > 0), drop = FALSE]
    if (ncol(Fm) >= 2) { hc <- hclust(dist(Fm), method = "ward.D2")
      write.csv(data.frame(order = seq_along(hc$order), cell_line = hc$labels[hc$order]),
                file.path(fig_dir, paste0("oncoplot_", tag_out, "_line_order.csv")), row.names = FALSE)
      cat("\nLine order (", tag_out, "): ", paste(hc$labels[hc$order], collapse = ", "), "  [", ncol(Fm), " marker genes]\n", sep = "") } else Fm <- NULL
  }

  # ---- columns: nine lines, then (all-state only) the knockdown lines in the same order as the tree --------------------------------------
  kd_l <- if (is_all && add_knockdown_cols && !is.null(kdl)) knockdown_lines else character(0)
  if (length(kd_l) && !is.null(hc)) kd_l <- kd_l[order(match(kd_l, hc$labels[hc$order]))]
  n_kd <- length(kd_l); n_main <- length(lines_all)
  col_names <- c(lines_all, if (n_kd) paste0(kd_l, " KD"))
  col_split <- if (n_kd) factor(c(rep("All cell lines: fusion-high vs low", n_main), rep("Knockdown: shNS vs shFLI1", n_kd)),
                                levels = c("All cell lines: fusion-high vs low", "Knockdown: shNS vs shFLI1")) else NULL
  kd_cells_ok <- n_kd > 0 && !is.null(kd_cells) && all(kd_l %in% kd_cells$line)
  kd_genes_ok <- n_kd > 0 && !is.null(kd_genes) && all(kd_l %in% kd_genes$line)
  pad0 <- function(m, kd = NULL) { m <- as.matrix(m); if (!n_kd) return(m)
    if (is.null(kd)) rbind(m, matrix(0, n_kd, ncol(m))) else rbind(m, as.matrix(kd)) }   # knockdown rows: real counts when available, else no bar
  kd_cell_df <- if (kd_cells_ok) { i <- match(kd_l, kd_cells$line); data.frame(High = kd_cells$ctrl[i], Low = kd_cells$trt[i], Unused = 0) }
  kd_gene_df <- if (kd_genes_ok) { i <- match(kd_l, kd_genes$line); data.frame(Higher = kd_genes$up[i], Lower = kd_genes$down[i]) }

  # ---- top annotation: bar charts only ---------------------------------------------------------------------------------------------------
  ann_args <- list(); ann_labels <- character(0)
  if (is_all) {
    if (!is.null(cells_hl)) {
      unused <- pmax(cells_per_line[lines_all] - cells_hl$n_high - cells_hl$n_low, 0)
      ann_args[["Cells"]] <- anno_barplot(pad0(data.frame(High = cells_hl$n_high, Low = cells_hl$n_low, Unused = unused), kd_cell_df),
                                          gp = gpar(fill = c("#B2182B", "#2166AC", "#CFCFCF"), col = NA), height = unit(1.7, "cm"))
    } else ann_args[["Cells"]] <- anno_barplot(pad0(cells_per_line[lines_all], if (kd_cells_ok) kd_cells$ctrl[match(kd_l, kd_cells$line)] + kd_cells$trt[match(kd_l, kd_cells$line)]), gp = gpar(fill = "#636363", col = NA), height = unit(1.7, "cm"))
    ann_labels <- c(ann_labels, "Cells")
    if (!is.null(gene_counts)) {
      main_tot <- gene_counts$up + gene_counts$down
      f_gene <- if (kd_genes_ok) max(1, ceiling(max(kd_gene_df$Higher + kd_gene_df$Lower) / max(main_tot, 1))) else 1     # knockdown gene bars are divided by this
      gene_ymax <- max(main_tot, if (kd_genes_ok) (kd_gene_df$Higher + kd_gene_df$Lower) / f_gene, 1) * 1.2
      ann_args[["Genes"]] <- anno_barplot(pad0(data.frame(Higher = gene_counts$up, Lower = gene_counts$down), if (kd_genes_ok) kd_gene_df / f_gene),
                                          gp = gpar(fill = c("#B2182B", "#2166AC"), col = NA), height = unit(1.7, "cm"), ylim = c(0, gene_ymax))
      ann_labels <- c(ann_labels, if (kd_genes_ok && f_gene > 1) paste0("Genes\n(KD bars / ", f_gene, ")") else "Genes")
    }
  } else {
    n_state <- if (state == "high") cells_hl$n_high else cells_hl$n_low
    ann_args[["Cells"]] <- anno_barplot(n_state, gp = gpar(fill = if (state == "high") "#B2182B" else "#2166AC", col = NA), height = unit(1.7, "cm"))
    ann_labels <- c(ann_labels, paste0("Cells (", state, ")"))
  }
  top_ha <- do.call(HeatmapAnnotation, c(ann_args, list(
    annotation_label = ann_labels, annotation_name_side = "left", annotation_name_rot = 0,
    annotation_name_gp = gpar(fontsize = 8), gap = unit(3, "mm"))))

  # ---- color scale: set by the nine lines (98th percentile of |value|); knockdown columns are divided to fit ---------------------------------
  lim <- 1
  if (is_all) { v <- abs(as.numeric(as.matrix(cbind(mk_df, key_df)))); v <- v[is.finite(v)]
                if (length(v)) lim <- max(1, ceiling(2 * quantile(v, 0.98)) / 2) }
  col_g <- if (is_all) colorRamp2(c(-lim, 0, lim), c("#2166AC", "white", "#B2182B")) else colorRamp2(c(-z_clip, 0, z_clip), c("#2166AC", "white", "#B2182B"))

  kd_raw <- function(df) {      # one row per knockdown line: avg_log2FC of shNS vs shFLI1 from DE_knockdown_per_line.csv (NA = not tested)
    g <- sub(" \\((act|rep|key|higher|lower)\\)$", "", colnames(df))
    k <- do.call(cbind, lapply(g, function(gg) vapply(kd_l, function(l) { x <- kdl$avg_log2FC[kdl$line == l & kdl$gene == gg]; if (length(x)) x[1] else NA_real_ }, numeric(1))))
    k <- as.data.frame(k); colnames(k) <- colnames(df); rownames(k) <- paste0(kd_l, " KD"); k
  }
  kd_factor <- function(df) { if (is.null(df) || !n_kd) return(1)
    q <- suppressWarnings(quantile(abs(as.matrix(kd_raw(df))), 0.95, na.rm = TRUE)); if (!is.finite(q)) return(1); max(1, round(q / lim, 1)) }
  add_kd <- function(df, f) if (is.null(df) || !n_kd) df else rbind(df, kd_raw(df) / f)
  f_mk <- kd_factor(mk_df); f_key <- kd_factor(key_df)
  kd_note <- function(f) if (n_kd && f > 1) paste0("\n(KD columns / ", f, ")") else ""

  g_title_mk  <- if (is_all) paste0("Marker log2FC\n(high vs low)", kd_note(f_mk)) else paste0("Marker z\n(", state, " cells)")
  g_title_key <- if (is_all) paste0(if (is_set) "Gene log2FC\n(high vs low)" else "Key gene log2FC\n(high vs low)", kd_note(f_key)) else paste0("Key gene z\n(", state, " cells)")
  key_lab <- if (!is_set) "RNA: key genes" else if (gene_set == "higher") "RNA: higher in fusion-high" else "RNA: higher in fusion-low"
  grp <- list()     # vertical subheadings, drawn on the right edge next to each block of rows
  if (!is.null(mk_df))  { top_ha <- c(top_ha, spacer(), row_ha(add_kd(mk_df, f_mk),   col_g, g_title_mk))
                          grp[[length(grp) + 1]] <- list(lab = "RNA: markers", first = colnames(mk_df)[1], n = ncol(mk_df)) }
  if (!is.null(key_df) && ev_on) {      # two blocks: top candidates of the fusion-high state, then of the fusion-low state (rows in rank order)
    top_ha <- c(top_ha, spacer(), row_ha(add_kd(key_df[, ev_hi_genes, drop = FALSE], f_key), col_g, g_title_key),
                        spacer(), row_ha(add_kd(key_df[, ev_lo_genes, drop = FALSE], f_key), col_g, g_title_key, legend = FALSE))
    grp[[length(grp) + 1]] <- list(lab = "Fusion-high", first = ev_hi_genes[1], n = length(ev_hi_genes))
    grp[[length(grp) + 1]] <- list(lab = "Fusion-low",  first = ev_lo_genes[1], n = length(ev_lo_genes))
  } else if (!is.null(key_df)) { top_ha <- c(top_ha, spacer(), row_ha(add_kd(key_df, f_key), col_g, g_title_key))
                          grp[[length(grp) + 1]] <- list(lab = key_lab, first = colnames(key_df)[1], n = ncol(key_df)) }

  # ---- motif rows (no ATAC for the knockdown lines: grey); the gene-set figures show only the motifs of their own direction ---------------------
  bottom_ha <- NULL
  if (add_motifs && !is.null(motif_sel) && (is_all || !is.null(mst))) {
    md <- motif_wide(if (is_all) "d" else mean_col)
    if (is_set) { keep <- if (gene_set == "higher") grepl("\\(high\\)", colnames(md)) else grepl("\\(low\\)", colnames(md)); md <- md[, keep, drop = FALSE] }
    if (!is_all) md <- as.data.frame(lapply(md, zs), row.names = rownames(md), check.names = FALSE)
    if (n_kd) { kdna <- as.data.frame(matrix(NA_real_, n_kd, ncol(md))); colnames(kdna) <- colnames(md); rownames(kdna) <- paste0(kd_l, " KD"); md <- rbind(md, kdna) }
    col_d <- if (is_all) colorRamp2(c(-motif_clip, 0, motif_clip), c("#2166AC", "white", "#B2182B")) else colorRamp2(c(-z_clip, 0, z_clip), c("#2166AC", "white", "#B2182B"))
    if (ncol(md)) {
      bottom_ha <- c(spacer(), row_ha(md, col_d, if (is_all) "Motif d\n(high - low)" else paste0("Motif z\n(", state, " cells)")))
      grp[[length(grp) + 1]] <- list(lab = if (is_all) "Motif d" else "Motif z", first = colnames(md)[1], n = ncol(md))
    }
  }

  # ---- genotype matrix: knockdown columns repeat the genotype of the same line ------------------------------------------------------
  mat_use <- if (n_kd) cbind(mat, mat[, kd_l, drop = FALSE]) else mat
  colnames(mat_use) <- col_names
  rn0 <- rownames(mat_use); rownames(mat_use) <- paste0(rn0, " ", frac_lab[rn0])    # "TP53 9/9": one line per gene, same size as the expression rows

  title <- if (is_set) paste0("Genes higher in fusion-", gene_set, " cells (top ", ncol(key_df), " by rule); cell lines clustered on the marker genes")
           else switch(state, all = paste0("Genotype landscape of the nine Ewing sarcoma lines (all carry EWSR1::FLI1)", if (n_kd) ", with FLI1 knockdown" else ""),
                  high = "Fusion-high cells: per-line profile (cell lines clustered on marker genes)", low = "Fusion-low cells: per-line profile (cell lines clustered on marker genes)")
  if (is_set) title <- sub("fusion-higher", "fusion-high", sub("fusion-lower", "fusion-low", title))
  h_use <- fig_h + 0.14 * max(0, (if (is.null(key_df)) 0 else ncol(key_df)) - 22) + if (ev_on) 2.0 else 0
  mk_op <- function(col_order = NULL, ttl = "", split = NULL) {
    args <- list(mat_use, alter_fun = alter_fun, col = col_map, get_type = function(x) strsplit(x, ";")[[1]],
      show_row_names = TRUE, row_names_side = "left", row_names_gp = gpar(fontsize = 7),
      show_column_names = TRUE, column_names_side = "bottom", column_names_rot = 45,
      top_annotation = top_ha, bottom_annotation = bottom_ha,
      right_annotation = rowAnnotation(Genotype = anno_block(gp = gpar(fill = "#E8E4D8", col = NA), labels = "Genotype",
                                                             labels_gp = gpar(fontsize = 6, fontface = "bold"), labels_rot = 270),
                                       width = unit(6, "mm"), show_annotation_name = FALSE),
      height = unit(geno_row_mm * length(genes_plot), "mm"), remove_empty_columns = FALSE, remove_empty_rows = FALSE, show_pct = FALSE,
      column_names_gp = gpar(fontsize = 9),
      heatmap_legend_param = list(title = "Alteration", at = present, labels = type_labels[present]),
      column_title = ttl, column_title_gp = gpar(fontsize = 12, fontface = "bold"))
    if (!is.null(col_order)) args$column_order <- col_order
    if (!is.null(split)) args$column_split <- split
    do.call(oncoPrint, args)
  }

  lg_none <- Legend(labels = "No alteration found in DepMap\n(not proof of wild type)", legend_gp = gpar(fill = "#F0F0F0"), title = "", labels_gp = gpar(fontsize = 9))
  lg_na   <- Legend(labels = "Not tested / no data\n(no ATAC for the knockdown lines)", legend_gp = gpar(fill = "#BDBDBD"), title = "", labels_gp = gpar(fontsize = 9))
  legs <- if (is_all) c(list(Legend(labels = c("Fusion-high cells / genes higher with fusion", "Fusion-low cells / genes lower with fusion",
                                               "Cells not used (middle of the score range)"),
                                    legend_gp = gpar(fill = c("#B2182B", "#2166AC", "#CFCFCF")), title = "Bar charts", labels_gp = gpar(fontsize = 9)), lg_none),
                        if (n_kd) list(lg_na))
          else list(lg_none)
  footnote <- paste0(
    "n/N = lines altered / lines DepMap could call (A4573 and PDX305 are not in DepMap). Fusion-high / fusion-low = top / bottom 20% of the fusion score within each line and cell-cycle phase.\n",
    "Cell lines are clustered (Ward.D2 on Euclidean distance) on the 8 marker genes only (6 activated, 2 repressed; each z-scored across the nine lines); other rows, cell counts, gene counts, genotype and motifs are not used. With nine lines the tree is descriptive.\n",
    if (is_all) paste0("Genes: each line's own high-vs-low test (", scheme_use, "), coding genes, adj p < ", padj_max, ", |log2FC| > ", lfc_min, ". ",
                       if (is_set) paste0("Rows: the ", ncol(key_df), " non-marker genes with the largest mean log2FC in this direction, same sign in >= ", auto_min_lines, " lines and significant in >= ", picked_min_sig_lines, " (ribosomal genes excluded; ", if (gene_set == "higher") "red = higher in fusion-high cells" else "blue = higher in fusion-low cells", "). ")
                       else if (ev_on) paste0("Gene rows: the ", evid_n, " top-ranked candidates of each state (", evid_file, ": evidence points, then rank); no filter on expression level or gene class. ")
                       else "Key genes: (key) = chosen by you, (higher)/(lower) = picked by rule, same sign in >= 7 lines, significant in >= 3, ribosomal genes excluded. ",
                       "Motif rows: d = standardized difference in motif activity, high minus low; * = fusion's own motif (positive control).",
                       if (!is.null(kg) && "log2FC_raw" %in% colnames(kg) && any(abs(kg$log2FC_high_vs_low - kg$log2FC_raw) > 1e-9, na.rm = TRUE))
                         "\nRNA log2FC is normalized per line (divided by that line's own effect size, see log2FC_line_scale.csv) so no single line dominates." else "",
                       if (n_kd) paste0("\nKnockdown columns (KD): same lines after FLI1 knockdown; bars = shNS cells (red) / shFLI1 cells (blue) and genes higher (red) / lower (blue) in shNS, same cutoffs (gene bars divided by the factor shown at left; true counts printed on the bars); RNA = log2FC shNS vs shFLI1; values divided by ", f_mk, " (markers) and ", f_key, " (genes) to fit the color scale of the nine lines (1 = not rescaled). Not phase-matched, so growth effects are included. Genotype repeated from the parent line; grey = gene not tested.") else "")
    else paste0("Every value comes from the ", state, " cells of that line only: mean expression (or mean motif activity), z-scored across the nine lines (red = above the other lines, blue = below). Key genes: (key) = chosen by you, (higher)/(lower) = picked by rule."))
  save_plots <- function(obj) for (ext in c("pdf", "png")) {
    ht_opt(HEATMAP_LEGEND_PADDING = unit(8, "mm"))      # room for the vertical subheadings between the plot and the legends
    f <- file.path(fig_dir, paste0("genotype_oncoplot_", tag_out, ".", ext))
    if (ext == "pdf") pdf(f, width = fig_w, height = h_use) else png(f, width = fig_w, height = h_use, units = "in", res = 200)
    draw(obj, annotation_legend_list = legs, merge_legends = TRUE, heatmap_legend_side = "right", padding = unit(c(50, 2, 20, 2), "mm"),
         column_title = if (n_kd) title else NULL, column_title_gp = gpar(fontsize = 12, fontface = "bold"))
    for (gg in grp) try(decorate_annotation(gg$first, {          # grey bar + vertical label spanning the whole block (3 mm rows, 0.4 mm gaps)
      hh <- gg$n * 3 + (gg$n - 1) * 0.4
      grid.rect(x = unit(1, "npc") + unit(1, "mm"), y = unit(1, "npc"), width = unit(6, "mm"), height = unit(hh, "mm"), just = c("left", "top"), gp = gpar(fill = "#E8E4D8", col = NA))
      grid.text(gg$lab, x = unit(1, "npc") + unit(4, "mm"), y = unit(1, "npc") - unit(hh / 2, "mm"), rot = 270, gp = gpar(fontsize = 7, fontface = "bold"))
    }, slice = if (n_kd) 2 else 1), silent = TRUE)
    if (kd_genes_ok && f_gene > 1) try(decorate_annotation("Genes", {      # true counts above the rescaled knockdown bars
      tot <- kd_gene_df$Higher + kd_gene_df$Lower
      grid.text(format(tot, big.mark = ","), x = unit((seq_len(n_kd) - 0.5) / n_kd, "npc"), y = unit(tot / f_gene / gene_ymax, "npc") + unit(1.5, "mm"), gp = gpar(fontsize = 6))
    }, slice = 2), silent = TRUE)
    if (n_kd) {      # blank the empty knockdown bar panels and the flat tree above the knockdown columns
      for (nm in intersect(c(if (!kd_cells_ok) "Cells", if (!kd_genes_ok) "Genes"), names(ann_args))) try(decorate_annotation(nm, {
        grid.rect(width = unit(1, "npc") + unit(2, "mm"), height = unit(1, "npc") + unit(2, "mm"), gp = gpar(fill = "white", col = NA)) }, slice = 2), silent = TRUE)
      try(decorate_column_dend("dend", { grid.rect(gp = gpar(fill = "white", col = NA)) }, slice = 2), silent = TRUE)
    }
    upViewport(0); grid.text(paste(unlist(lapply(strsplit(footnote, "\n")[[1]], strwrap, width = 190)), collapse = "\n"), x = unit(2, "mm"), y = unit(2.5, "mm"), just = c("left", "bottom"), gp = gpar(fontsize = 6.5, col = "grey30"))
    dev.off(); ht_opt(RESET = TRUE)
  }
  ok <- FALSE
  if (!is.null(hc)) ok <- tryCatch({
    if (n_kd) {   # dendrogram for the nine lines only: the knockdown slice gets a flat tree in the order of the parent lines
      dm <- cbind(t(Fm), matrix(0, ncol(Fm), n_kd)); colnames(dm) <- col_names
      hc_fun <- function(m) { n <- if (nrow(m) %in% c(n_main, n_kd)) nrow(m) else ncol(m); if (n == n_main) hc else flat_hc(n) }
      dend_ht <- Heatmap(dm, name = "dend", col = colorRamp2(c(0, 1), c("white", "white")),
        cluster_columns = hc_fun, column_dend_reorder = FALSE,
        column_split = col_split, cluster_column_slices = FALSE, cluster_rows = FALSE, show_heatmap_legend = FALSE,
        show_row_names = FALSE, show_column_names = FALSE, height = unit(0.1, "mm"), column_dend_height = unit(1.5, "cm"),
        column_title = levels(col_split), column_title_gp = gpar(fontsize = 10, fontface = "bold"), rect_gp = gpar(col = NA))
    } else {
      dend_ht <- Heatmap(matrix(0, 1, length(lines_all), dimnames = list("x", lines_all)), name = "dend",
        col = colorRamp2(c(0, 1), c("white", "white")), cluster_columns = hc, cluster_rows = FALSE, show_heatmap_legend = FALSE,
        show_row_names = FALSE, show_column_names = FALSE, height = unit(0.1, "mm"), column_dend_height = unit(1.5, "cm"),
        column_title = title, column_title_gp = gpar(fontsize = 12, fontface = "bold"), rect_gp = gpar(col = NA))
    }
    save_plots(dend_ht %v% mk_op(NULL, "")); TRUE
  }, error = function(e) { while (!is.null(dev.list())) dev.off(); ht_opt(RESET = TRUE)
    message("Dendrogram layout failed (", conditionMessage(e), "). Using the clustered order without a tree."); FALSE })
  if (!ok) save_plots(mk_op(if (!is.null(hc)) c(hc$order, n_main + seq_len(n_kd)) else NULL, title, col_split))
  cat("Saved genotype_oncoplot_", tag_out, ".pdf / .png in ", fig_dir, "\n", sep = "")
}

for (st in states) try(build_plot(st), silent = FALSE)
if (make_geneset_oncoplots) for (gs_ in c("higher", "lower")) try(build_plot("all", gs_), silent = FALSE)
}  # end Part B

## =============================================================================================================================
## PART C. Other report figures (saved tables only; the Fig4 panels are in Part A and the oncoplot is Fig 2 in Part B)
##   Fig1            fusion score, shNS vs shFLI1, per knockdown line                  knockdown_score_check.csv
##   Fig3            pooled fusion-high vs low log2FC against knockdown log2FC          group_significant_genes.csv
##   Fig5            tumour replication of the three-point candidates                   primary_tumors/tumour_candidate_replication.csv
##   FigTEAD         TEAD1-4 RNA and motif activity per line                            keygenes_by_line.csv, motif_fusion_perline_all.csv
##   FigTRPM4_TEAD1  TRPM4 and TEAD1 per cell line and per primary-tumour sample        DE_per_line.csv, primary_tumors/tumour_candidate_replication.csv
## =============================================================================================================================
if (make_extra) {

good_depth_tumours <- c("SCPCS000490", "SCPCS000492", "SCPCS000493")     # tumour samples with enough nuclei for a per-sample test; the rest are shown as low depth
tum_file <- "primary_tumors/tumour_candidate_replication.csv"            # find_file() looks in output_dir and data_dir, so the sub-folder goes in the name
num_cell <- function(x) suppressWarnings(as.numeric(sub("\\*", "", as.character(x))))   # tumour cells hold "0.61*" (* = adj p < 0.05)
sig_cell <- function(x) grepl("\\*", as.character(x))

## ---- Fig1: fusion score per knockdown line -------------------------------------------------------------------------------------
try({
  k <- read_out("knockdown_score_check.csv")
  k$ln <- sub(kd_line_strip, "", as.character(k[[kd_line_col]])); k$cnd <- as.character(k[[kd_cond_col]])
  w <- k %>% group_by(ln, cnd) %>% summarise(s = weighted.mean(mean_score, n), .groups = "drop") %>%      # cell-weighted mean over the samples of that line and condition
    pivot_wider(names_from = cnd, values_from = s) %>% as.data.frame()
  if (!all(c(kd_ctrl, kd_trt) %in% colnames(w))) stop("knockdown_score_check.csv: expected conditions ", kd_ctrl, " and ", kd_trt, "; found ", paste(setdiff(colnames(w), "ln"), collapse = ", "))
  w <- w[order(-w[[kd_ctrl]]), ]; yy <- rev(seq_len(nrow(w)))
  write.csv(w, file.path(fig_dir, "Fig1_knockdown_score_values.csv"), row.names = FALSE)
  save_fig("Fig1_knockdown_score", 5, 3.3, {
    par(mar = c(4, 5.5, 3, 1), mgp = c(2.4, 0.7, 0))
    xr <- range(c(w[[kd_ctrl]], w[[kd_trt]])); xr <- xr + c(-1, 1) * 0.08 * diff(xr)
    plot(NA, xlim = xr, ylim = c(0.5, nrow(w) + 0.5), yaxt = "n", xlab = "Fusion score (cell-weighted mean per line)", ylab = "", bty = "l")
    abline(v = 0, lty = 3, col = "grey70")
    segments(w[[kd_trt]], yy, w[[kd_ctrl]], yy, col = "grey60", lwd = 2)
    points(w[[kd_ctrl]], yy, pch = 21, bg = RED, cex = 1.6); points(w[[kd_trt]], yy, pch = 22, bg = BLUE, cex = 1.6)
    axis(2, at = yy, labels = w$ln, las = 1, tick = FALSE)
    legend("top", inset = c(0, -0.22), xpd = NA, horiz = TRUE, bty = "n", cex = 0.8, pch = c(21, 22), pt.bg = c(RED, BLUE), pt.cex = 1.3,
           legend = c("shNS (fusion intact)", "shFLI1 (FLI1 knocked down)"))
  })
}, silent = FALSE)

## ---- Fig3: pooled contrast vs knockdown -----------------------------------------------------------------------------------------
try({
  g3 <- read_out("group_significant_genes.csv")
  if (!"kd_log2FC" %in% colnames(g3)) stop("group_significant_genes.csv has no kd_log2FC column (01 did not find the knockdown DE when it ran).")
  a <- g3 %>% filter(set == "AllLines", !noncoding, !is.na(kd_log2FC)) %>% distinct(gene, .keep_all = TRUE)
  if (nrow(a) < 10) stop("Fewer than 10 AllLines genes with a knockdown value; check that 'AllLines' is a set in group_significant_genes.csv.")
  ag <- sign(a$log2FC) == sign(a$kd_log2FC)
  rho <- suppressWarnings(cor(a$log2FC, a$kd_log2FC, method = "spearman"))
  lab <- unique(c(intersect(c("TRPM4", "TEAD1"), a$gene), a$gene[order(-abs(a$log2FC * a$kd_log2FC))][1:6]))
  write.csv(a[, intersect(c("gene", "log2FC", "kd_log2FC", "kd_status"), colnames(a))], file.path(fig_dir, "Fig3_concordance_values.csv"), row.names = FALSE)
  save_fig("Fig3_knockdown_concordance", 5.5, 5.2, {
    par(mar = c(4, 4, 4, 1.5), mgp = c(2.4, 0.7, 0))
    plot(a$log2FC, a$kd_log2FC, pch = ifelse(ag, 16, 1), cex = 0.6, col = ifelse(ag, adjustcolor("grey25", 0.5), "grey55"), bty = "l",
         xlab = "log2FC, fusion-high vs fusion-low (all lines pooled)", ylab = "log2FC, shNS vs shFLI1 (FLI1 knockdown)")
    abline(h = 0, v = 0, lty = 3, col = "grey70")
    ii <- match(lab, a$gene); points(a$log2FC[ii], a$kd_log2FC[ii], pch = 16, cex = 0.9, col = "black")
    text(a$log2FC[ii], a$kd_log2FC[ii], lab, pos = 4, cex = 0.7, xpd = NA)
    title(main = sprintf("Knockdown moves %.0f%% of %d pooled-significant genes\nthe same way as the high-vs-low contrast", 100 * mean(ag), nrow(a)), cex.main = 0.8, font.main = 1, adj = 0)
    legend("topleft", bty = "n", cex = 0.75, pch = c(16, 1), col = c("grey25", "grey55"), legend = c("same direction", "opposite direction"))
  })
}, silent = FALSE)

## ---- Fig5: tumour replication of the three-point candidates --------------------------------------------------------------------------
try({
  cr <- read_out(tum_file)
  cr <- cr[!is.na(cr$n_samples), ]                                       # testable in the tumours
  if (!nrow(cr)) stop("No candidate has a tumour result in ", tum_file)
  samp <- grep("^SCPCS", colnames(cr), value = TRUE)
  cr$state <- factor(cr$state, levels = c("fusion-high state", "fusion-low state"))
  cr$rep <- as.logical(cr$replicates_cell_line)
  cr <- cr[order(cr$state, !cr$rep, -abs(cr$cl_log2FC)), ]
  M <- cbind(cr$cl_log2FC, sapply(samp, function(s) num_cell(cr[[s]]))); rownames(M) <- cr$gene
  S <- cbind(as.logical(cr$cl_sig), sapply(samp, function(s) sig_cell(cr[[s]])))
  colnames(M) <- c("Cell lines", sub("^SCPCS0*", "S", samp))
  csplit <- factor(c("Cell lines", ifelse(samp %in% good_depth_tumours, "Good depth", "Low depth")),
                   levels = c("Cell lines", "Good depth", "Low depth"))
  M <- M[, order(csplit), drop = FALSE]; S <- S[, order(csplit), drop = FALSE]; csplit <- sort(csplit)
  nh <- sum(cr$state == "fusion-high state"); nl <- sum(cr$state == "fusion-low state")
  rh <- sum(cr$rep[cr$state == "fusion-high state"]); rl <- sum(cr$rep[cr$state == "fusion-low state"])
  write.csv(cr[, c("gene", "state", "evidence_points", "cl_log2FC", "cl_sig", "mean_log2FC", "same_sign_samples", "n_samples", "rep")], file.path(fig_dir, "Fig5_replication_values.csv"), row.names = FALSE)
  ra <- rowAnnotation(Replicates = anno_simple(ifelse(cr$rep, "yes", "no"), col = c(yes = "grey15", no = "#ECEAE4"), width = unit(3, "mm")),
                      annotation_name_gp = gpar(fontsize = 8))
  ht <- Heatmap(M, name = "log2FC", col = colorRamp2(c(-2, 0, 2), c(BLUE, "white", RED)), na_col = "#ECEAE4",
                cluster_rows = FALSE, cluster_columns = FALSE, row_split = cr$state, column_split = csplit, row_title_rot = 0,
                row_title_gp = gpar(fontsize = 9, fontface = "bold"), column_title_gp = gpar(fontsize = 9, fontface = "bold"),
                row_names_gp = gpar(fontsize = 7), column_names_gp = gpar(fontsize = 8), column_names_rot = 45, rect_gp = gpar(col = "white", lwd = 0.5),
                right_annotation = ra, heatmap_legend_param = list(title = "log2FC\n(red: higher in\nfusion-high; clipped\nat +/-2)"),
                cell_fun = function(j, i, x, y, w, h, fill) if (isTRUE(S[i, j])) grid.text("*", x, y, gp = gpar(fontsize = 10)))
  lg_nt <- Legend(labels = "Not tested / no data", legend_gp = gpar(fill = "#ECEAE4"), title = "", labels_gp = gpar(fontsize = 8))
  ttl <- sprintf("Tumour replication of the three-point candidates\n%d of %d fusion-high and %d of %d fusion-low replicate\n(S490-S496 = primary tumours; * = adj p < 0.05)", rh, nh, rl, nl)
  save_fig("Fig5_tumour_replication", 6.5, max(6, 0.17 * nrow(M) + 2.2),
           draw(ht, column_title = ttl, column_title_gp = gpar(fontsize = 9, fontface = "bold", lineheight = 1.1), annotation_legend_list = list(lg_nt), merge_legends = TRUE,
                padding = unit(c(2, 2, 2, 2), "mm")))
}, silent = FALSE)

## ---- FigTEAD: TEAD1-4 RNA and motif activity per line ------------------------------------------------------------------------------------
try({
  kg_t <- read_out("keygenes_by_line.csv"); pl_t <- read_out("motif_fusion_perline_all.csv")
  tg <- c("TEAD1", "TEAD2", "TEAD3", "TEAD4"); have <- intersect(tg, unique(kg_t$gene))
  if (length(setdiff(tg, have))) message("FigTEAD: not in keygenes_by_line.csv, so not drawn: ", paste(setdiff(tg, have), collapse = ", "),
                                       ". Put them in key_genes_user in config.R and rerun section 8 of 01_rna_de_enrichment.R.")
  if (!length(have)) stop("None of TEAD1-4 is in keygenes_by_line.csv.")
  rna <- kg_t %>% filter(gene %in% have, cell_line %in% ews_lines) %>% distinct(cell_line, gene, .keep_all = TRUE) %>%
    select(cell_line, gene, v = log2FC_high_vs_low) %>% pivot_wider(names_from = gene, values_from = v) %>% as.data.frame()
  rna <- rna[match(ews_lines, rna$cell_line), have, drop = FALSE]; rownames(rna) <- ews_lines
  mot <- pl_t %>% filter(grepl("^TEAD[1-4]", motif), cell_line %in% ews_lines) %>% select(cell_line, motif, d) %>%
    pivot_wider(names_from = motif, values_from = d) %>% as.data.frame()
  if (!nrow(mot) || ncol(mot) < 2) stop("No TEAD motif in motif_fusion_perline_all.csv.")
  mot <- mot[match(ews_lines, mot$cell_line), setdiff(colnames(mot), "cell_line"), drop = FALSE]; rownames(mot) <- ews_lines
  o <- if ("TEAD1" %in% have) order(rna$TEAD1) else seq_along(ews_lines)       # lines ordered by TEAD1 RNA, most fusion-low first
  rna <- as.matrix(rna[o, , drop = FALSE]); mot <- as.matrix(mot[o, , drop = FALSE])
  write.csv(data.frame(cell_line = rownames(rna), rna, check.names = FALSE), file.path(fig_dir, "FigTEAD_rna_values.csv"), row.names = FALSE)
  write.csv(data.frame(cell_line = rownames(mot), mot, check.names = FALSE), file.path(fig_dir, "FigTEAD_motif_values.csv"), row.names = FALSE)
  lim_r <- max(1, ceiling(2 * max(abs(rna), na.rm = TRUE)) / 2); lim_m <- 0.6
  printer <- function(m, lim) function(j, i, x, y, w, h, fill) if (!is.na(m[i, j])) grid.text(sprintf("%.2f", m[i, j]), x, y, gp = gpar(fontsize = 7, col = if (abs(m[i, j]) > 0.6 * lim) "white" else "black"))
  h1 <- Heatmap(rna, name = "RNA log2FC\n(high vs low)", col = colorRamp2(c(-lim_r, 0, lim_r), c(BLUE, "white", RED)), na_col = "#ECEAE4",
                cluster_rows = FALSE, cluster_columns = FALSE, column_title = "RNA", column_title_gp = gpar(fontsize = 10, fontface = "bold"),
                row_names_side = "left", row_names_gp = gpar(fontsize = 8), column_names_gp = gpar(fontsize = 8), column_names_rot = 45,
                rect_gp = gpar(col = "white"), cell_fun = printer(rna, lim_r), width = unit(8 * ncol(rna), "mm"))
  h2 <- Heatmap(mot, name = "Motif d\n(high - low)", col = colorRamp2(c(-lim_m, 0, lim_m), c(BLUE, "white", RED)), na_col = "#ECEAE4",
                cluster_rows = FALSE, cluster_columns = FALSE, column_title = "Motif activity", column_title_gp = gpar(fontsize = 10, fontface = "bold"),
                show_row_names = FALSE, column_names_gp = gpar(fontsize = 8), column_names_rot = 45, rect_gp = gpar(col = "white"),
                cell_fun = printer(mot, lim_m), width = unit(8 * ncol(mot), "mm"))
  save_fig("FigTEAD_per_line", 4 + 0.45 * (ncol(rna) + ncol(mot)), 4.2,
           draw(h1 + h2, column_title = "TEAD1-4 in each line: fusion-high vs fusion-low (lines ordered by TEAD1 RNA)", column_title_gp = gpar(fontsize = 10, fontface = "bold"),
                ht_gap = unit(6, "mm"), padding = unit(c(2, 2, 2, 2), "mm")))
}, silent = FALSE)

## ---- FigTRPM4_TEAD1: per cell line and per primary-tumour sample ----------------------------------------------------------------------------
try({
  dl <- read_out("DE_per_line.csv"); tr <- read_out(tum_file)
  gg <- c("TRPM4", "TEAD1"); gcol <- c(TRPM4 = RED, TEAD1 = BLUE); gpch <- c(TRPM4 = 21, TEAD1 = 22)
  samp <- grep("^SCPCS", colnames(tr), value = TRUE)
  pick_line <- function(g, f) vapply(ews_lines, function(l) { i <- which(dl$line == l & dl$gene == g); if (length(i)) f(dl[i[1], ]) else NA_real_ }, numeric(1))
  v_line <- sapply(gg, function(g) pick_line(g, function(r) r$avg_log2FC)); s_line <- sapply(gg, function(g) pick_line(g, function(r) as.numeric(r$p_val_adj < padj_cut)) == 1)
  v_tum <- sapply(gg, function(g) { r <- tr[tr$gene == g, samp, drop = FALSE]; if (nrow(r)) num_cell(unlist(r[1, ])) else rep(NA_real_, length(samp)) })
  s_tum <- sapply(gg, function(g) { r <- tr[tr$gene == g, samp, drop = FALSE]; if (nrow(r)) sig_cell(unlist(r[1, ])) else rep(NA, length(samp)) })
  xs <- c(seq_along(ews_lines), 10 + seq_along(samp)); V <- rbind(v_line, v_tum); S2 <- rbind(s_line, s_tum)
  rownames(V) <- c(ews_lines, samp)
  write.csv(data.frame(entity = rownames(V), V, check.names = FALSE), file.path(fig_dir, "FigTRPM4_TEAD1_values.csv"), row.names = FALSE)
  yl <- range(V, na.rm = TRUE); yl <- yl + c(-1, 1) * 0.12 * diff(yl)
  low <- 10 + which(!samp %in% good_depth_tumours)
  save_fig("FigTRPM4_TEAD1_per_line_tumour", 7.5, 3.8, {
    par(mar = c(4.5, 4, 3, 8.5), mgp = c(2.4, 0.7, 0))
    plot(NA, xlim = c(0.4, max(xs) + 0.6), ylim = yl, xaxt = "n", xlab = "", ylab = "log2FC, fusion-high vs fusion-low", bty = "l")
    if (length(low)) rect(min(low) - 0.5, yl[1], max(low) + 0.5, yl[2], col = "grey94", border = NA)
    abline(h = 0, lty = 3, col = "grey70"); abline(v = 10, col = "grey80")
    axis(1, at = xs, labels = c(ews_lines, sub("^SCPCS0*", "S", samp)), las = 2, tick = FALSE, cex.axis = 0.85)
    for (j in seq_along(gg)) { g <- gg[j]; dx <- c(-0.17, 0.17)[j]; fill <- ifelse(S2[, g] %in% TRUE, gcol[[g]], "white")
      points(xs + dx, V[, g], pch = gpch[[g]], bg = fill, col = gcol[[g]], cex = 1.3) }
    mtext("Cell lines", side = 3, at = 5, line = 0.4, cex = 0.8); mtext("Primary tumours", side = 3, at = 13.5, line = 0.4, cex = 0.8)
    if (length(low)) text(mean(low), yl[2], "low depth", cex = 0.65, col = "grey40", adj = c(0.5, 1.2))
    par(xpd = NA)
    legend(x = max(xs) + 1, y = yl[2], bty = "n", cex = 0.8, pch = c(21, 22, 21), col = c(RED, BLUE, "grey40"), pt.bg = c(RED, BLUE, "white"),
           legend = c("TRPM4", "TEAD1", "open: adj p >= 0.05"))
  })
}, silent = FALSE)

}  # end Part C
