# 01_rna_de_enrichment.R
# RNA side of the project, from the Seurat objects to the gene lists, enrichment results and the per-line inputs the figures need.
#
#   1. Load all_parents_seurat.rds, keep the 9 Ewing lines, score the 8 fusion genes, score the cell cycle
#   2. Phase-matched fusion-high / fusion-low groups (the cell-cycle stratification; definitions in config.R)  -> cell_groups.csv
#   3. Differential expression, fusion-high vs fusion-low, each scope an independent test:
#        all 9 lines pooled, each genotype group pooled, and each line on its own
#   4. Knockdown object: shNS vs shFLI1 score check and DE
#   5. Gene tables: significant genes per scope with line support and knockdown agreement; summary per scope
#   6. Pathway enrichment: over-representation (Hallmark, GO:BP) and GSEA, per scope
#   7. ChEA3 gene lists (higher / lower with fusion), per scope
#   8. Per-line inputs for the oncoplot (marker and key genes, cell counts) and a check against the paper's long-read fusion calls
#
# Each section has a switch below. Every file written is listed at the end. This script replaces: EwS_pipeline_v2, EwS_pipeline_clean,
# fusion_status_*_pipeline, EwS_quintile_analysis, EwS_phase_matched_genotypes, EwS_group_pooled_DE, EwS_group_independent_DE (RNA parts),
# EwS_pathway_enrichment(_v2), EwS_knockdown_score_check, EwS_oncoplot_line_inputs(_v2) (RNA parts), EwS_longread_classification_DE.
# Drug / dependency annotation (IUPHAR, DepMap, PhaSepDB) is not in here: it belongs to the target-prioritisation step, which is not done yet.
#


source("config.R")
suppressPackageStartupMessages({ library(Seurat); library(dplyr); library(tidyr) })
set.seed(42)

run_de          <- FALSE    # section 3
run_knockdown   <- TRUE    # section 4
run_enrichment  <- FALSE    # section 6 (needs msigdbr and fgsea)
run_lists       <- FALSE    # section 7
run_line_inputs <- FALSE    # section 8
run_linequintile <- FALSE  # sensitivity only: also build plain within-line quintiles (NOT phase matched) and write them to cell_groups.csv
out <- function(f) file.path(output_dir, f)
written <- character(0); note_file <- function(f) { written <<- c(written, f); invisible(f) }
save_csv <- function(x, f) { write.csv(x, out(f), row.names = FALSE); note_file(f) }

## =============================================================================================================================
## 1. Load, score, cell cycle
## =============================================================================================================================
seu <- readRDS(file.path(data_dir, all_parents_file))
DefaultAssay(seu) <- gex                                   # must come first: the default assay cannot be deleted
for (a in setdiff(Assays(seu), gex)) seu[[a]] <- NULL      # RNA only here; the ATAC and motif assays belong to 02
gc()
seu <- NormalizeData(seu)
seu <- AddModuleScore(seu, features = list(intersect(act_v2, rownames(seu))), name = "Act")
seu <- AddModuleScore(seu, features = list(intersect(rev_v2, rownames(seu))), name = "Rev")
seu$score_v2 <- seu$Act1 - seu$Rev1
ews <- subset(seu, subset = cell_line %in% ews_lines); rm(seu); gc()
ews <- CellCycleScoring(ews, s.features = intersect(cc.genes.updated.2019$s.genes, rownames(ews)),
                        g2m.features = intersect(cc.genes.updated.2019$g2m.genes, rownames(ews)), set.ident = FALSE)
meta <- ews@meta.data; meta$cell <- rownames(meta); meta$cell_line <- as.character(meta$cell_line)
cat("Ewing cells:", nrow(meta), " lines:", paste(sort(unique(meta$cell_line)), collapse = ", "), "\n")

## =============================================================================================================================
## 2. Phase-matched groups
## =============================================================================================================================
g_pm <- assign_phase_matched(meta, "score_v2", frac, min_stratum)          # named by cell: "high" / "low" / "mid"
meta$group <- g_pm[meta$cell]
if (run_linequintile) meta$group_linequintile <- assign_line_quintile(meta, "score_v2", frac)[meta$cell]
cat("\nPhase-matched groups:", sum(g_pm == "high"), "high /", sum(g_pm == "low"), "low /", sum(g_pm == "mid"), "not used\n")
cat("\nPhase composition (% of cells) in each group; should be about equal by design:\n")
print(round(100 * prop.table(table(group = meta$group[meta$group != "mid"], Phase = meta$Phase[meta$group != "mid"]), 1), 1))
cat("\nCells per line and group:\n"); print(table(line = meta$cell_line, group = meta$group))

keep_cols <- intersect(c("cell", "cell_line", "Phase", "S.Score", "G2M.Score", "Act1", "Rev1", "score_v2", "group", "group_linequintile", "fus"), names(meta))
save_csv(meta[, keep_cols], "cell_groups.csv")
cells_by_line <- meta %>% group_by(cell_line) %>%
  summarise(n_total = n(), n_high = sum(group == "high"), n_low = sum(group == "low"), n_not_used = sum(group == "mid"),
            score_sd = sd(score_v2), score_iqr = IQR(score_v2),
            score_median_high = median(score_v2[group == "high"]), score_median_low = median(score_v2[group == "low"]), .groups = "drop")
save_csv(cells_by_line, "cells_by_line.csv")

## =============================================================================================================================
## 3. Differential expression, fusion-high vs fusion-low (positive log2FC = higher in fusion-high)
## =============================================================================================================================
de_for <- function(cells) {
  o <- subset(ews, cells = cells); o$grp <- g_pm[colnames(o)]; Idents(o) <- "grp"
  de <- FindMarkers(o, ident.1 = "high", ident.2 = "low", test.use = "wilcox", min.pct = de_min_pct, logfc.threshold = 0)
  de$gene <- rownames(de); rm(o); gc(); de
}
de_scope <- list(); de_line <- NULL
if (run_de) {
  # a scope pools the cells of its lines only (other lines are excluded completely); groups were assigned WITHIN each line,
  # so every line contributes equal numbers of high and low cells
  for (sc in names(scopes)) {
    cells <- meta$cell[meta$cell_line %in% scopes[[sc]] & meta$group != "mid"]
    cat("\nDE scope", sc, "(", paste(scopes[[sc]], collapse = ", "), "):", sum(meta$group[match(cells, meta$cell)] == "high"), "high /",
        sum(meta$group[match(cells, meta$cell)] == "low"), "low\n")
    de_scope[[sc]] <- de_for(cells)
    save_csv(de_scope[[sc]], paste0("DE_pooled_", sc, ".csv"))
  }
  # each line on its own (the unit of replication)
  tab_hi <- table(meta$cell_line[meta$group == "high"]); tab_lo <- table(meta$cell_line[meta$group == "low"])
  lines_use <- intersect(names(tab_hi[tab_hi >= min_cells_line]), names(tab_lo[tab_lo >= min_cells_line]))
  cat("\nLines with enough cells for their own DE:", paste(lines_use, collapse = ", "), "\n")
  de_line <- bind_rows(lapply(lines_use, function(l) {
    cat("DE in", l, "...\n"); de_for(meta$cell[meta$cell_line == l & meta$group != "mid"]) %>% mutate(line = l) }))
  save_csv(de_line, "DE_per_line.csv")
} else {
  for (sc in names(scopes)) { f <- out(paste0("DE_pooled_", sc, ".csv")); if (file.exists(f)) de_scope[[sc]] <- read.csv(f) }
  if (file.exists(out("DE_per_line.csv"))) de_line <- read.csv(out("DE_per_line.csv"))
}

## =============================================================================================================================
## 4. Knockdown: shNS (fusion intact) vs shFLI1
## =============================================================================================================================
de_kd <- NULL
if (run_knockdown) {
  kd <- readRDS(file.path(data_dir, knockdown_file))
  DefaultAssay(kd) <- gex; for (a in setdiff(Assays(kd), gex)) kd[[a]] <- NULL; gc()
  if (!kd_cond_col %in% colnames(kd@meta.data)) { print(colnames(kd@meta.data))
    stop("Column '", kd_cond_col, "' not in the knockdown object; set kd_cond_col / kd_ctrl / kd_trt in config.R.", call. = FALSE) }
  kd <- NormalizeData(kd)
  kd <- AddModuleScore(kd, features = list(intersect(act_v2, rownames(kd))), name = "Act")
  kd <- AddModuleScore(kd, features = list(intersect(rev_v2, rownames(kd))), name = "Rev")
  kd$fusion_score <- kd$Act1 - kd$Rev1
  km <- kd@meta.data
  grp_cols <- intersect(c(kd_cond_col, kd_sample_col, kd_line_col), colnames(km))
  kd_score <- km %>% group_by(across(all_of(grp_cols))) %>%
    summarise(n = n(), mean_score = mean(fusion_score), median_score = median(fusion_score), .groups = "drop")
  cat("\nFusion score in the knockdown (should be lower in", kd_trt, "):\n"); print(as.data.frame(kd_score))
  cat("Wilcoxon p (score by condition):", wilcox.test(km$fusion_score ~ km[[kd_cond_col]])$p.value, "\n")
  save_csv(kd_score, "knockdown_score_check.csv")
  Idents(kd) <- kd_cond_col
  de_kd <- FindMarkers(kd, ident.1 = kd_ctrl, ident.2 = kd_trt, test.use = "wilcox", min.pct = de_min_pct, logfc.threshold = kd_logfc_threshold)
  de_kd$gene <- rownames(de_kd); save_csv(de_kd, "DE_knockdown.csv")
  if (kd_line_col %in% colnames(km)) {       # per-line knockdown DE, no log2FC threshold, so every tested gene is present
    km$line_clean <- sub(kd_line_strip, "", as.character(km[[kd_line_col]]))     # "A673_shNS" -> "A673"
    cat("\nKnockdown cells per line and condition:\n"); print(table(km$line_clean, km[[kd_cond_col]]))
    de_kd_line <- bind_rows(lapply(sort(unique(km$line_clean)), function(l) {
      o <- subset(kd, cells = rownames(km)[km$line_clean == l]); Idents(o) <- kd_cond_col
      d <- FindMarkers(o, ident.1 = kd_ctrl, ident.2 = kd_trt, test.use = "wilcox", min.pct = de_min_pct, logfc.threshold = 0)
      d$gene <- rownames(d); d$line <- l; d }))
    de_kd_line <- de_kd_line[de_kd_line$line %in% unique(km$line_clean), ]
    save_csv(de_kd_line, "DE_knockdown_per_line.csv")
  } else message("No '", kd_line_col, "' column in the knockdown object: per-line knockdown DE skipped.")
  rm(kd); gc()
} else if (file.exists(out("DE_knockdown.csv"))) de_kd <- read.csv(out("DE_knockdown.csv"))
if (!is.null(de_kd)) { kd_tab <- de_kd %>% filter(!gene %in% markers8) %>% transmute(gene, kd_log2FC = round(avg_log2FC, 3), kd_p_adj = p_val_adj) }

## =============================================================================================================================
## 5. Gene tables: significant genes per scope, with line support and knockdown agreement
## =============================================================================================================================
sig_tab <- NULL
if (length(de_scope)) {
  sig_tab <- bind_rows(lapply(names(de_scope), function(sc) {
    ls <- scopes[[sc]]
    support <- if (!is.null(de_line)) de_line %>% filter(line %in% ls) %>% group_by(gene) %>%
      summarise(n_lines = n(), n_pos = sum(avg_log2FC > 0), n_neg = sum(avg_log2FC < 0), n_lines_sig = sum(p_val_adj < padj_cut), .groups = "drop") else NULL
    d <- de_scope[[sc]] %>% filter(!gene %in% markers8, p_val_adj < padj_cut, abs(avg_log2FC) > fc_cut) %>%
      transmute(set = sc, gene, log2FC = round(avg_log2FC, 3), p_adj = signif(p_val_adj, 2), pct_high = pct.1, pct_low = pct.2)
    if (!is.null(support)) d <- d %>% left_join(support, by = "gene") %>%
      mutate(set_size = length(ls), lines_same_sign = ifelse(log2FC > 0, n_pos, n_neg),
             # detected (>= 10% of cells) in EVERY line of the group and moving the same way in all of them
             all_lines_same_sign = !is.na(n_lines) & n_lines == set_size & lines_same_sign == n_lines) %>% select(-n_pos, -n_neg)
    d
  }))
  if (!is.null(de_kd)) sig_tab <- sig_tab %>% left_join(kd_tab, by = "gene") %>%
    mutate(kd_status = case_when(is.na(kd_log2FC) ~ "not_tested",
                                 kd_p_adj < padj_cut & abs(kd_log2FC) > fc_cut & sign(kd_log2FC) == sign(log2FC) ~ "agrees",
                                 kd_p_adj < padj_cut & abs(kd_log2FC) > fc_cut ~ "opposes", TRUE ~ "not_significant")) %>% select(-kd_p_adj)
  sig_tab$noncoding <- is_noncoding(sig_tab$gene)
  save_csv(sig_tab, "group_significant_genes.csv")

  summ <- bind_rows(lapply(names(de_scope), function(sc) {
    d <- de_scope[[sc]] %>% filter(!gene %in% markers8); s <- d %>% filter(p_val_adj < padj_cut, abs(avg_log2FC) > fc_cut)
    r <- data.frame(scope = sc, n_lines = length(scopes[[sc]]), n_genes_tested = nrow(d), n_sig = nrow(s), n_up = sum(s$avg_log2FC > 0), n_down = sum(s$avg_log2FC < 0))
    if (!is.null(de_kd)) { kdd <- de_kd %>% filter(!gene %in% markers8)
      sh <- inner_join(d, kdd, by = "gene", suffix = c("_s", "_kd")); bo <- inner_join(s, kdd %>% filter(p_val_adj < padj_cut, abs(avg_log2FC) > fc_cut), by = "gene", suffix = c("_s", "_kd"))
      r$kd_rho <- round(cor(sh$avg_log2FC_s, sh$avg_log2FC_kd, method = "spearman"), 3)
      r$pct_same_direction_as_kd <- round(100 * mean(sign(bo$avg_log2FC_s) == sign(bo$avg_log2FC_kd)), 1) }
    r }))
  cat("\nSummary per scope (marker genes excluded; kd = knockdown):\n"); print(summ, row.names = FALSE)
  save_csv(summ, "de_summary_by_scope.csv")
}

## =============================================================================================================================
## 6. Pathway enrichment: over-representation (ORA) and GSEA, per scope
## =============================================================================================================================
if (run_enrichment && length(de_scope)) {
  for (p in c("msigdbr", "fgsea")) if (!requireNamespace(p, quietly = TRUE)) stop("Install ", p, " (fgsea: BiocManager::install('fgsea'))", call. = FALSE)
  get_sets <- function(coll, sub = NULL) {      # msigdbr changed its argument names between versions
    x <- tryCatch(msigdbr::msigdbr(species = "Homo sapiens", collection = coll, subcollection = sub),
                  error = function(e) msigdbr::msigdbr(species = "Homo sapiens", category = coll, subcategory = sub))
    split(x$gene_symbol, x$gs_name) }
  pathways <- c(setNames(get_sets("H"), paste0("Hallmark|", names(get_sets("H")))),
                { g <- get_sets("C5", "GO:BP"); setNames(g, paste0("GO_BP|", names(g))) })
  pathways <- lapply(pathways, unique)

  ora_one <- function(genes, universe, min_size = 10, max_size = 500) {     # hypergeometric test, universe = genes tested in the DE
    genes <- intersect(genes, universe); N <- length(universe); K <- length(genes)
    r <- bind_rows(lapply(names(pathways), function(nm) { s <- intersect(pathways[[nm]], universe)
      if (length(s) < min_size || length(s) > max_size) return(NULL)
      ov <- intersect(genes, s); if (!length(ov)) return(NULL)
      data.frame(pathway = nm, n_overlap = length(ov), n_set = length(s), p = phyper(length(ov) - 1, length(s), N - length(s), K, lower.tail = FALSE),
                 genes = paste(ov, collapse = ",")) }))
    if (!nrow(r)) return(NULL); r$padj <- p.adjust(r$p, "BH"); r[order(r$p), ] }
  ora_all <- list(); gsea_all <- list()
  for (sc in names(de_scope)) {
    d <- de_scope[[sc]] %>% filter(!gene %in% markers8)
    s <- d %>% filter(p_val_adj < padj_cut, abs(avg_log2FC) > fc_cut, !is_noncoding(gene))
    for (dir in c("higher", "lower")) {
      g <- if (dir == "higher") s$gene[s$avg_log2FC > 0] else s$gene[s$avg_log2FC < 0]
      r <- ora_one(g, d$gene); if (!is.null(r)) ora_all[[paste(sc, dir)]] <- cbind(scope = sc, direction = dir, n_query = length(g), r)
    }
    # GSEA: genes ranked by the mean per-line log2FC across the lines of the scope (line-balanced); a gene must be tested in >= line_frac of the lines
    if (!is.null(de_line)) {
      ls <- intersect(scopes[[sc]], unique(de_line$line)); need <- ceiling(line_frac * length(ls))
      rk <- de_line %>% filter(line %in% ls, !gene %in% markers8) %>% group_by(gene) %>% summarise(n = n(), lfc = mean(avg_log2FC), .groups = "drop") %>% filter(n >= need)
      stats <- setNames(rk$lfc, rk$gene); cat("GSEA", sc, ":", length(stats), "ranked genes from", length(ls), "lines\n")
      f <- fgsea::fgseaMultilevel(pathways, stats, minSize = 10, maxSize = 500)
      f$leadingEdge <- vapply(f$leadingEdge, paste, character(1), collapse = ",")
      gsea_all[[sc]] <- cbind(scope = sc, n_lines = length(ls), as.data.frame(f))
    }
  }
  ora_res <- bind_rows(ora_all); save_csv(ora_res, "enrichment_ora.csv")
  cat("\nORA terms with adj p < 0.05 per scope and direction:\n"); print(as.data.frame(ora_res %>% filter(padj < padj_cut) %>% count(scope, direction)), row.names = FALSE)
  if (length(gsea_all)) { gsea_res <- bind_rows(gsea_all); save_csv(gsea_res, "enrichment_gsea.csv")
    cat("\nGSEA pathways with adj p < 0.05 per scope (positive NES = higher in fusion-high):\n"); print(as.data.frame(gsea_res %>% filter(padj < padj_cut) %>% count(scope)), row.names = FALSE) }
}

## =============================================================================================================================
## 7. ChEA3 gene lists
## =============================================================================================================================
if (run_lists && length(de_scope)) {
  ldir <- out("chea3_gene_lists"); dir.create(ldir, showWarnings = FALSE)
  cnt <- list()
  for (sc in names(de_scope)) {
    d <- de_scope[[sc]] %>% filter(!gene %in% markers8, p_val_adj < padj_cut, !is_noncoding(gene)) %>% mutate(l = round(avg_log2FC, 3)) %>% filter(abs(l) >= fc_cut)
    for (dir in c("higher", "lower")) { g <- if (dir == "higher") d$gene[d$l > 0] else d$gene[d$l < 0]
      writeLines(g, file.path(ldir, paste0(sc, "_", dir, ".txt"))); cnt[[paste(sc, dir)]] <- data.frame(scope = sc, direction = dir, n_genes = length(g)) }
  }
  cnt <- bind_rows(cnt); save_csv(cnt, "chea3_gene_list_counts.csv"); note_file("chea3_gene_lists/<scope>_<higher|lower>.txt")
  cat("\nChEA3 gene lists (coding, non-marker, adj p < ", padj_cut, ", |log2FC| >= ", fc_cut, "):\n", sep = ""); print(cnt, row.names = FALSE)
}

## =============================================================================================================================
## 8. Per-line inputs for the oncoplot, and a check against the paper's long-read fusion calls
## =============================================================================================================================
if (run_line_inputs) {
  expr_all <- GetAssayData(ews, assay = gex, layer = "data")
  lines_here <- intersect(ews_lines, unique(meta$cell_line))
  stat <- bind_rows(lapply(lines_here, function(l) {
    x <- meta[meta$cell_line == l, ]; h <- x$cell[x$group == "high"]; lo <- x$cell[x$group == "low"]
    Xh <- expr_all[, h, drop = FALSE]; Xl <- expr_all[, lo, drop = FALSE]
    data.frame(cell_line = l, gene = rownames(expr_all), mean_high = Matrix::rowMeans(Xh), mean_low = Matrix::rowMeans(Xl),
               log2FC_high_vs_low = log2(mean_expm1(Xh) + 1) - log2(mean_expm1(Xl) + 1),
               pct_high = Matrix::rowMeans(Xh > 0), pct_low = Matrix::rowMeans(Xl > 0), stringsAsFactors = FALSE) }))
  # per-line normalization: divide each line's log2FC by its own effect size (line_norm_q quantile of |log2FC| over reasonably expressed
  # non-marker coding genes), then multiply by the median of those sizes so the units stay log2FC-like. Lines with many strong DE genes
  # (e.g. CHLA10) no longer dominate. line_norm = "none" keeps the raw values.
  ok_g <- stat %>% group_by(gene) %>% summarise(pct = mean(pmax(pct_high, pct_low)), .groups = "drop") %>%
    filter(pct >= auto_min_pct, !gene %in% markers8, !is_noncoding(gene)) %>% pull(gene)
  lsz <- stat %>% filter(gene %in% ok_g) %>% group_by(cell_line) %>% summarise(size = quantile(abs(log2FC_high_vs_low), line_norm_q, na.rm = TRUE), .groups = "drop")
  if (line_norm == "none") lsz$size <- median(lsz$size)
  stat$log2FC_raw <- stat$log2FC_high_vs_low
  stat$log2FC_norm <- stat$log2FC_high_vs_low / lsz$size[match(stat$cell_line, lsz$cell_line)] * median(lsz$size)
  if (line_norm != "none") stat$log2FC_high_vs_low <- stat$log2FC_norm     # gene picking below and the oncoplot use the normalized value
  save_csv(lsz, "log2FC_line_scale.csv"); cat("\nPer-line effect size (", line_norm_q, " quantile of |log2FC|):\n", sep = ""); print(as.data.frame(lsz))
  # genes picked by rule: same direction in >= auto_min_lines lines, reasonably expressed, largest mean effect (markers and non-coding excluded)
  agg <- stat %>% group_by(gene) %>% summarise(mean_lfc = mean(log2FC_high_vs_low), n_pos = sum(log2FC_high_vs_low > 0), n_neg = sum(log2FC_high_vs_low < 0),
                                               pct = mean(pmax(pct_high, pct_low)), .groups = "drop") %>%
    filter(!gene %in% markers8, !is_noncoding(gene), pct >= auto_min_pct)
  # picked genes must also be significant (adj p < padj_cut) in the line's own high-vs-low test in >= picked_min_sig_lines lines, in the same direction, and (optionally) are not ribosomal / mitochondrial-ribosomal genes
  if (picked_need_sig && !is.null(de_line) && nrow(de_line)) {
    sg <- de_line %>% filter(p_val_adj < padj_cut) %>% group_by(gene) %>%
      summarise(n_sig_pos = sum(avg_log2FC > 0), n_sig_neg = sum(avg_log2FC < 0), .groups = "drop")
    agg <- agg %>% left_join(sg, by = "gene") %>% mutate(n_sig_pos = coalesce(n_sig_pos, 0L), n_sig_neg = coalesce(n_sig_neg, 0L))
    # keep the 7-line same-sign rule, and additionally require significance in >= picked_min_sig_lines lines (single-line tests have low power)
    agg <- agg %>% mutate(n_pos = ifelse(n_sig_pos >= picked_min_sig_lines, n_pos, 0L), n_neg = ifelse(n_sig_neg >= picked_min_sig_lines, n_neg, 0L))
  } else if (picked_need_sig) message("DE_per_line.csv not available: picked genes are not filtered for significance (run section 3 first).")
  if (picked_drop_ribo) agg <- agg %>% filter(!grepl(ribo_pat, gene))
  auto_up <- agg %>% filter(n_pos >= auto_min_lines) %>% slice_max(mean_lfc, n = n_auto_each, with_ties = FALSE)
  auto_dn <- agg %>% filter(n_neg >= auto_min_lines) %>% slice_min(mean_lfc, n = n_auto_each, with_ties = FALSE)
  user_ok <- intersect(key_genes_user, rownames(expr_all))
  if (length(setdiff(key_genes_user, user_ok))) message("Not found in the RNA data, skipped: ", paste(setdiff(key_genes_user, user_ok), collapse = ", "))
  cat("\nPicked genes available: higher =", sum(agg$n_pos >= auto_min_lines), "| lower =", sum(agg$n_neg >= auto_min_lines), "(after the rules)\n")
  mkdf <- function(x, r) if (nrow(x)) data.frame(gene = x$gene, role = r) else NULL     # an empty list no longer stops the script
  roles <- bind_rows(data.frame(gene = intersect(act_v2, rownames(expr_all)), role = "marker_activated"),
                     data.frame(gene = intersect(rev_v2, rownames(expr_all)), role = "marker_repressed"),
                     data.frame(gene = user_ok, role = "user"), mkdf(auto_up, "auto_higher"),
                     mkdf(auto_dn, "auto_lower")) %>% distinct(gene, .keep_all = TRUE)
  save_csv(stat %>% inner_join(roles, by = "gene"), "keygenes_by_line.csv")
  # top genes per direction for the two gene-set oncoplots (03): same rule as the picked genes, but n_dir_each of them in each direction
  dir_up <- agg %>% filter(n_pos >= auto_min_lines) %>% slice_max(mean_lfc, n = n_dir_each, with_ties = FALSE)
  dir_dn <- agg %>% filter(n_neg >= auto_min_lines) %>% slice_min(mean_lfc, n = n_dir_each, with_ties = FALSE)
  roles_dir <- bind_rows(mkdf(dir_up, "dir_higher"), mkdf(dir_dn, "dir_lower"))
  save_csv(stat %>% inner_join(roles_dir, by = "gene"), "dirgenes_by_line.csv")
  cat("\nKey genes: yours =", paste(user_ok, collapse = ", "), "| picked higher =", paste(auto_up$gene, collapse = ", "),
      "| picked lower =", paste(auto_dn$gene, collapse = ", "), "\n")
  rm(expr_all)
}
if ("fus" %in% names(meta)) {      # does the RNA-defined group agree with the paper's long-read fusion detection? (fusion read present per cell)
  fr <- meta %>% filter(group != "mid") %>% group_by(cell_line, group) %>% summarise(n = n(), pct_fusion_read = round(100 * mean(fus == "EWSR1_FLI1"), 1), .groups = "drop") %>%
    pivot_wider(names_from = group, values_from = c(n, pct_fusion_read))
  cat("\n% of cells with an EWSR1::FLI1 long-read call, by RNA-defined group:\n"); print(as.data.frame(fr), row.names = FALSE)
  save_csv(fr, "fusion_reads_by_group.csv")
} else message("No 'fus' column in the object: long-read comparison skipped.")

writeLines(capture.output(sessionInfo()), out("sessionInfo_01.txt")); note_file("sessionInfo_01.txt")
cat("\nDone. Files written to", output_dir, ":\n"); cat(paste0("  ", written), sep = "\n")
