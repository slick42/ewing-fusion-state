# 06_tumor_selectivity_tead.R
# Two follow-ups to 05_primary_tumors.R, both done at a common sequencing depth so libraries and cell types can be compared:
#
#   A. Tumour selectivity: is each candidate gene expressed in tumour nuclei more than in the non-tumour nuclei of the same sample
#      (immune, endothelial, stromal, epithelial)? A dependency that normal cells express just as much is a toxicity risk.
#   B. TEAD activity: the 22-gene YAP/TAZ-TEAD target score (Wang et al. 2018, Cell Reports; PMC6326181) per library and per fusion group,
#      and whether TEAD1 expression is coupled to it. TEAD1 mRNA being present does not mean TEAD is active.
#
# Run AFTER 05_primary_tumors.R (needs tumour_sample_qc.csv and tumour_cell_groups.csv in output/primary_tumors/).
#

source("config.R")
suppressPackageStartupMessages({ library(SingleCellExperiment); library(dplyr); library(Matrix); library(ggplot2) })
set.seed(1)

tum_base <- file.path(data_dir, "primaryTumors/SCPCP000015_single-cell-experiment_2026-11-16/SCPCP000015_single-cell")
fig_dir <- file.path(output_dir, "figures"); dir.create(fig_dir, showWarnings = FALSE)
tum_dir <- file.path(output_dir, "primary_tumors"); tout <- function(f) file.path(tum_dir, f)

depth_main      <- 2000     # common depth for the 3 well-sequenced libraries (selectivity + TEAD)
depth_low       <- 400      # sensitivity for the TEAD comparison across all 6 libraries (S495 is mostly below this, so it keeps few nuclei)
min_class_cells <- 25       # a non-tumour class needs this many nuclei (after thinning) in a sample to be used
min_tumour_cells <- 200
ratio_cut       <- 0.58     # log2 ratio of 0.58 = 1.5-fold
eps_cpm         <- 0.1      # pseudo-expression (per 10,000 UMIs) so near-zero genes do not give huge ratios
min_tumour_pct  <- 5        # below this detection in tumour nuclei, a ratio is not interpretable

# YAP/TAZ-TEAD target genes: Wang et al. 2018 (CTGF = CCN2, CYR61 = CCN1 in current symbols). Edit freely.
tead_targets <- c("MYOF", "AMOTL2", "LATS2", "CCN2", "CCN1", "ANKRD1", "ASAP1", "AXL", "F3", "IGFBP3", "CRIM1", "FJX1", "FOXF2", "GADD45A", "CCDC80",
                  "NT5E", "DOCK5", "PTPN14", "ARHGEF17", "NUAK2", "TGFB2", "RBMS3")
tead_family  <- c("TEAD1", "TEAD2", "TEAD3", "TEAD4", "YAP1", "WWTR1")
controls     <- c("FLI1", "NKX2-2", "PTPRC", "PECAM1", "COL1A1")      # expected: FLI1 / NKX2-2 tumour, PTPRC immune, PECAM1 endothelial, COL1A1 stromal

sel_genes <- unique(c(watch_genes, "TEAD1", "IGF1R", "GPX4", "TXNRD1", "SEPSECS", "EEFSEC", "PSTK", "SEPHS2", "VRK1", "VRK2", "STAG1", "STAG2", "NIPBL", "CCND1", "CDK4",
                      "GLS", "UGCG", "PRKCE", "NR3C1", "SLC4A7", "NEK7", "CAMK2D", "SMAD3", "ATP1A1", "HMGB1", "FURIN", "FEN1", "TRIM8", controls))
cf <- find_file("target_candidates_ranked.csv", required = FALSE)
if (!is.na(cf)) { cr <- read.csv(cf); sel_genes <- unique(c(sel_genes, cr$gene[cr$evidence_points >= 3 & cr$druggable])) }


qc <- read.csv(tout("tumour_sample_qc.csv")); cg <- read.csv(tout("tumour_cell_groups.csv"))
main_samples <- qc$sample[qc$status == "main"]; use_samples <- qc$sample[qc$status %in% c("main", "low_depth")]

map_class <- function(a) { a2 <- tolower(a)
  ifelse(grepl("^tumor", a2), "tumor",
  ifelse(grepl("macrophage|monocyte|myeloid|t cell|b cell|leukocyte|dendritic|natural killer|mast|neutrophil|plasma", a2), "immune",
  ifelse(grepl("endothel", a2), "endothelial",
  ifelse(grepl("fibroblast|stromal|pericyte|smooth muscle|muscle|osteo|mesenchym|chondro|adipo", a2), "stromal",
  ifelse(grepl("epithelial", a2), "epithelial", ifelse(grepl("neuron|glia|astro|schwann", a2), "neural", NA)))))) }

thin_counts <- function(M, target) {
  tot <- Matrix::colSums(M); keep <- tot >= target; M <- as(M[, keep, drop = FALSE], "CsparseMatrix"); tot <- tot[keep]
  p <- pmin(1, target / tot); colidx <- rep(seq_len(ncol(M)), diff(M@p))
  M@x <- as.numeric(rbinom(length(M@x), as.integer(round(M@x)), p[colidx])); drop0(M) }

load_all_nuclei <- function(s) {
  f <- list.files(file.path(tum_base, s), pattern = "_processed\\.rds$", full.names = TRUE); x <- readRDS(f)
  sym <- rowData(x)$gene_symbol; m <- counts(x); rownames(m) <- sym; keep <- !is.na(sym) & sym != ""; m <- m[keep, , drop = FALSE]
  m <- m[order(Matrix::rowSums(m), decreasing = TRUE), , drop = FALSE]; m <- m[!duplicated(rownames(m)), , drop = FALSE]
  colnames(m) <- paste0(s, "_", colnames(x)); ann <- colData(x)$openscpca_celltype_annotation
  dbl <- colData(x)$scDblFinder_class %in% "doublet"
  list(counts = m[, !dbl, drop = FALSE], cls = map_class(ann[!dbl])) }

# thin, scale to 10k, return dense matrix (genes x nuclei) of scaled expression for the requested genes
scaled_genes <- function(M, genes) { cs <- Matrix::colSums(M); S <- M %*% Diagonal(x = 1e4 / cs); as.matrix(S[intersect(genes, rownames(S)), , drop = FALSE]) }

## ---- A. selectivity + B. TEAD, one pass over the libraries -------------------------------------------------------------------
sel_long <- list(); tead_rows <- list(); tead_gene_rows <- list(); cell_scores <- list()
for (s in use_samples) {
  cat("\n", s, ": loading ...\n", sep = ""); l <- load_all_nuclei(s); if (all(is.na(l$cls))) next
  for (dp in unique(c(if (s %in% main_samples) depth_main, depth_low))) {
    M <- thin_counts(l$counts, dp); cls <- l$cls[match(colnames(M), colnames(l$counts))]
    ok <- !is.na(cls); M <- M[, ok, drop = FALSE]; cls <- cls[ok]
    ct <- table(cls); cat("  depth", dp, ": nuclei kept by class:", paste(names(ct), ct, collapse = ", "), "\n")
    if (sum(cls == "tumor") < min_tumour_cells) { cat("  fewer than", min_tumour_cells, "tumour nuclei at this depth: skipped\n"); next }
    X <- scaled_genes(M, unique(c(sel_genes, tead_targets, tead_family)))
    L <- log1p(X)
    # A. selectivity (only at the main depth)
    if (dp == depth_main) {
      classes <- c("tumor", names(ct)[names(ct) != "tumor" & ct >= min_class_cells])
      sel_long[[s]] <- bind_rows(lapply(classes, function(cl) { i <- which(cls == cl)
        data.frame(sample = s, class = cl, n_nuclei = length(i), gene = rownames(X), pct_detected = round(100 * rowMeans(X[, i, drop = FALSE] > 0), 2),
                   mean_per10k = rowMeans(X[, i, drop = FALSE])) }))
    }
    # B. TEAD activity, tumour nuclei only
    ti <- which(cls == "tumor"); tn <- colnames(M)[ti]; tg <- intersect(tead_targets, rownames(L))
    info <- cg[match(tn, cg$cell), ]
    sc <- data.frame(cell = tn, sample = s, depth = dp, group = info$group, fusion_score = info$score_v2,
                     tead_target_score = colMeans(L[tg, ti, drop = FALSE]), tead_targets_detected = colSums(X[tg, ti, drop = FALSE] > 0),
                     TEAD1 = if ("TEAD1" %in% rownames(L)) L["TEAD1", ti] else NA)
    cell_scores[[paste(s, dp)]] <- sc
    sub_rows <- function(d, lab) data.frame(sample = s, depth = dp, subset = lab, n_nuclei = nrow(d), n_targets_present = length(tg),
      mean_target_score = round(mean(d$tead_target_score), 4), mean_targets_detected_per_nucleus = round(mean(d$tead_targets_detected), 3),
      mean_TEAD1 = round(mean(d$TEAD1), 3), pct_TEAD1 = round(100 * mean(d$TEAD1 > 0), 1),
      spearman_TEAD1_vs_target = round(suppressWarnings(cor(d$TEAD1, d$tead_target_score, method = "spearman")), 3),
      spearman_fusion_vs_target = round(suppressWarnings(cor(d$fusion_score, d$tead_target_score, method = "spearman", use = "complete.obs")), 3),
      spearman_fusion_vs_TEAD1 = round(suppressWarnings(cor(d$fusion_score, d$TEAD1, method = "spearman", use = "complete.obs")), 3))
    tead_rows[[paste(s, dp)]] <- bind_rows(sub_rows(sc, "all"), sub_rows(sc[sc$group %in% "high", ], "fusion_high"), sub_rows(sc[sc$group %in% "low", ], "fusion_low"))
    tead_gene_rows[[paste(s, dp)]] <- data.frame(sample = s, depth = dp, gene = intersect(c(tead_targets, tead_family), rownames(X)),
      pct_detected = round(100 * rowMeans(X[intersect(c(tead_targets, tead_family), rownames(X)), ti, drop = FALSE] > 0), 2),
      mean_lognorm = round(rowMeans(L[intersect(c(tead_targets, tead_family), rownames(X)), ti, drop = FALSE]), 4))
  }
  rm(l); gc()
}

## ---- A: selectivity summary ----------------------------------------------------------------------------------------------------
sl <- bind_rows(sel_long); write.csv(sl, tout("tumour_selectivity_by_sample_class.csv"), row.names = FALSE)
tum <- sl %>% filter(class == "tumor") %>% select(sample, gene, tum_pct = pct_detected, tum_cpm = mean_per10k)
non <- sl %>% filter(class != "tumor") %>% inner_join(tum, by = c("sample", "gene")) %>% mutate(log2_tum_over_class = log2((tum_cpm + eps_cpm) / (mean_per10k + eps_cpm)))
closest <- non %>% group_by(sample, gene) %>% slice_min(log2_tum_over_class, n = 1, with_ties = FALSE) %>%
  transmute(sample, gene, tum_pct, closest_class = class, closest_class_n = n_nuclei, closest_class_pct = pct_detected, min_log2_ratio = round(log2_tum_over_class, 2)) %>% ungroup()
write.csv(closest, tout("tumour_selectivity_closest_normal_class.csv"), row.names = FALSE)
summ <- closest %>% group_by(gene) %>% summarise(n_samples = n(), mean_tumour_pct = round(mean(tum_pct), 1), median_min_log2_ratio = round(median(min_log2_ratio), 2),
  closest_class = paste(sort(unique(closest_class)), collapse = "/"), max_normal_pct = max(closest_class_pct), .groups = "drop") %>%
  mutate(selectivity = case_when(mean_tumour_pct < min_tumour_pct ~ "low detection in tumour (not interpretable)", median_min_log2_ratio >= ratio_cut ~ "tumour-enriched",
                                 median_min_log2_ratio <= -ratio_cut ~ "higher in a normal cell type", TRUE ~ "shared with normal cells"))
if (!is.na(cf)) summ <- left_join(summ, cr %>% select(any_of(c("gene", "evidence_points", "state", "druggable"))), by = "gene")
write.csv(summ %>% arrange(desc(median_min_log2_ratio)), tout("tumour_selectivity_summary.csv"), row.names = FALSE)
cat("\nControls (expected: FLI1 / NKX2-2 tumour-enriched, PTPRC / PECAM1 / COL1A1 higher in a normal cell type):\n"); print(summ %>% filter(gene %in% controls), row.names = FALSE)
cat("\nKey candidates:\n"); print(summ %>% filter(gene %in% c("GPX4", "TXNRD1", "SEPSECS", "EEFSEC", "PSTK", "SEPHS2", "VRK1", "STAG1", "IGF1R", "GLS", "UGCG", "PRKCE", "NR3C1", "TEAD1", "SMAD3", "CDK4", "CCND1")) %>%
  select(gene, n_samples, mean_tumour_pct, median_min_log2_ratio, closest_class, max_normal_pct, selectivity), row.names = FALSE)
cat("\nNon-tumour nuclei available per sample and class (after thinning):\n"); print(sl %>% distinct(sample, class, n_nuclei) %>% arrange(sample, class), row.names = FALSE)

## ---- B: TEAD activity ------------------------------------------------------------------------------------------------------------
te <- bind_rows(tead_rows) %>% left_join(qc %>% select(sample, patient, timing, site_type, tissue, status), by = "sample")
write.csv(te, tout("tead_activity_by_sample.csv"), row.names = FALSE); write.csv(bind_rows(tead_gene_rows), tout("tead_target_genes_by_sample.csv"), row.names = FALSE)
cs <- bind_rows(cell_scores)
# fusion-high vs fusion-low target score within each library (nuclei-level test, optimistic)
hl <- bind_rows(lapply(split(cs, list(cs$sample, cs$depth), drop = TRUE), function(d) { h <- d$tead_target_score[d$group %in% "high"]; lo <- d$tead_target_score[d$group %in% "low"]
  if (length(h) < 30 || length(lo) < 30) return(NULL)
  data.frame(sample = d$sample[1], depth = d$depth[1], n_high = length(h), n_low = length(lo), mean_target_high = round(mean(h), 4), mean_target_low = round(mean(lo), 4),
             low_minus_high = round(mean(lo) - mean(h), 4), p_wilcox = signif(wilcox.test(lo, h)$p.value, 3)) }))
write.csv(hl, tout("tead_target_score_high_vs_low.csv"), row.names = FALSE)
cat("\nTEAD target score at common depth (", depth_main, " UMIs; main libraries):\n", sep = "")
print(te %>% filter(depth == depth_main, subset == "all") %>% select(sample, timing, site_type, n_nuclei, mean_target_score, mean_targets_detected_per_nucleus, mean_TEAD1, pct_TEAD1, spearman_TEAD1_vs_target, spearman_fusion_vs_target), row.names = FALSE)
cat("\nFusion-low minus fusion-high target score (positive = more TEAD-target expression in fusion-low):\n"); print(hl, row.names = FALSE)
cat("\nSensitivity at ", depth_low, " UMIs, all libraries that keep enough nuclei:\n", sep = "")
print(te %>% filter(depth == depth_low, subset == "all") %>% select(sample, site_type, n_nuclei, mean_target_score, mean_TEAD1, spearman_TEAD1_vs_target, spearman_fusion_vs_target), row.names = FALSE)
cat("Interpretation: TEAD1 mRNA high but target score low / uncoupled (spearman_TEAD1_vs_target near 0) = TEAD1 present without a TEAD target programme.\n",
    "Primary vs metastasis rests on 1 usable primary and 2 metastases (low-depth libraries are noisy): descriptive only.\n", sep = "")

## ---- figures ---------------------------------------------------------------------------------------------------------------------
fa <- closest %>% filter(gene %in% summ$gene[summ$mean_tumour_pct >= min_tumour_pct]) %>% mutate(gene = factor(gene, levels = summ$gene[order(summ$median_min_log2_ratio)]))
fa <- fa %>% filter(gene %in% unique(c(tail(levels(fa$gene), 45), head(levels(fa$gene), 15), "FLI1", "PTPRC")))
if (nrow(fa)) {
  pa <- ggplot(fa, aes(sample, gene, fill = pmax(pmin(min_log2_ratio, 3), -3))) + geom_tile(colour = "white") + geom_text(aes(label = closest_class), size = 2) +
    scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", limits = c(-3, 3), name = "log2 tumour /\nclosest normal class") + theme_minimal(base_size = 9) +
    labs(x = NULL, y = NULL, title = "Tumour selectivity at common depth", subtitle = "Red: tumour nuclei express more than the closest non-tumour class. Text = that class.")
  ggsave(file.path(fig_dir, "Fig6A_tumour_selectivity.pdf"), pa, width = 7, height = 11)
}
fb <- cs %>% filter(depth == depth_main, group %in% c("high", "low")) %>% mutate(grp = factor(group, c("high", "low")))
if (nrow(fb)) {
  pb <- ggplot(fb, aes(grp, tead_target_score, fill = grp)) + geom_violin(scale = "width", alpha = 0.6) + geom_boxplot(width = 0.15, outlier.size = 0.3, fill = "white") +
    facet_wrap(~sample) + scale_fill_manual(values = c(high = "#b2182b", low = "#2166ac"), guide = "none") + theme_bw(base_size = 10) +
    labs(x = "fusion group", y = "YAP/TAZ-TEAD target score (log-normalised, mean of 22 genes)", title = "TEAD target-gene expression by fusion group, at common depth")
  ggsave(file.path(fig_dir, "Fig6B_tead_target_score.pdf"), pb, width = 8, height = 4.5)
}
cat("\nDone. Files in", tum_dir, ": tumour_selectivity_summary.csv, tumour_selectivity_closest_normal_class.csv, tumour_selectivity_by_sample_class.csv,",
    "tead_activity_by_sample.csv, tead_target_genes_by_sample.csv, tead_target_score_high_vs_low.csv; figures Fig6A, Fig6B in", fig_dir, "\n")
