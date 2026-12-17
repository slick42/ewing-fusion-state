# 05_primary_tumors.R
# Replication of the fusion-high vs fusion-low analysis in PATIENT tumours (ScPCA project SCPCP000015, snRNA-seq, 10x v3.1).
#
#   1. Load the tumour libraries (xenografts excluded), keep tumour nuclei, normalise each sample on its own
#   2. Same 8-gene fusion score and the same top / bottom 20% rule, matched for cell-cycle phase AND sequencing depth, inside each sample
#      (no batch correction is needed: every comparison is high vs low WITHIN one sample, so the sample is its own control)
#   3. DE per sample (Wilcoxon) and a paired pseudobulk DE with the PATIENT as the replicate
#   4. Compare with the cell-line results: effect-size correlation, sign agreement, signature enrichment (fgsea), candidate genes
#   5. Sanity checks: score vs the portal's own EWS-high / EWS-low labels, depth confounding, TEAD1 by site / disease timing
#
# Run after 01_rna_de_enrichment.R (needs DE_pooled_AllLines.csv and DE_per_line.csv in output_dir).
#


source("config.R")
suppressPackageStartupMessages({ library(SingleCellExperiment); library(Seurat); library(dplyr); library(Matrix); library(ggplot2) })
set.seed(1)

## ---- settings --------------------------------------------------------------------------------------------------------------
tum_base <- file.path(data_dir, "primaryTumors/SCPCP000015_single-cell-experiment_2026-11-16/SCPCP000015_single-cell")
fig_dir  <- file.path(output_dir, "figures"); dir.create(fig_dir, showWarnings = FALSE)
tum_dir  <- file.path(output_dir, "primary_tumors"); dir.create(tum_dir, showWarnings = FALSE)
tout <- function(f) file.path(tum_dir, f)

tumour_samples <- c("SCPCS000490", "SCPCS000492", "SCPCS000493", "SCPCS000494", "SCPCS000495", "SCPCS000496", "SCPCS000749")   # no xenografts
tumor_label_pattern <- "^tumor"            # nuclei whose portal annotation (openscpca_celltype_annotation) matches are kept as malignant
min_tumor_cells     <- 300                 # a library with fewer tumour nuclei is dropped (S749 has 89 cells in total)
low_depth_cut       <- 1500                # median counts per nucleus below this = "low_depth"
use_low_depth_in_consensus <- FALSE
depth_match         <- TRUE                # groups are matched for phase AND depth tertile (nuclei depth varies much more than in the cell lines)
min_group_cells     <- 30                  # high and low group each need at least this many nuclei
rep_min_lfc         <- 0.15                # a gene "replicates" when its mean tumour log2FC has the cell-line sign and is at least this large
dedup_ties_seed     <- 1
run_pseudobulk      <- TRUE
# No hand-picked gene lists are used: the tumour DE is genome-wide and the figures label the genes the data select (largest consistent tumour effect
# among the cell-line genes that replicate). Script 04's candidates are only LOOKED UP afterwards, to compare with the cell-line findings.
n_label <- 6                        # genes labelled per direction in Fig5A
n_heat  <- 15                       # genes per direction in the Fig5B heatmap
run_targeted_checks <- FALSE        # TRUE = also run the hypothesis-driven TEAD1 / YAP / CCN1 panel (section 5); not part of the unbiased analysis

## ---- 1. sample table and loading ---------------------------------------------------------------------------------------------
meta_all <- read.delim(file.path(tum_base, "single-cell_metadata.tsv"), stringsAsFactors = FALSE)
sample_tab <- meta_all %>% filter(scpca_sample_id %in% tumour_samples, sample_type == "Tumor", is_xenograft == "False" | is_xenograft == FALSE) %>%
  transmute(sample = scpca_sample_id, library = scpca_library_id, patient = participant_id, timing = disease_timing, site_type = primary_or_metastasis,
            tissue = tissue_location, treatment = treatment_status, fusion = fusion_status)
stopifnot(nrow(sample_tab) > 0)

load_sample <- function(s) {
  f <- list.files(file.path(tum_base, s), pattern = "_processed\\.rds$", full.names = TRUE)
  x <- readRDS(f); cd <- as.data.frame(colData(x))
  sym <- rowData(x)$gene_symbol; m <- counts(x); rownames(m) <- sym
  # several Ensembl IDs can share a symbol: keep the best-detected one
  keep <- !is.na(sym) & sym != ""; m <- m[keep, , drop = FALSE]
  ord <- order(Matrix::rowSums(m), decreasing = TRUE); m <- m[ord, , drop = FALSE]; m <- m[!duplicated(rownames(m)), , drop = FALSE]
  colnames(m) <- paste0(s, "_", colnames(m)); rownames(cd) <- colnames(m)
  list(counts = m, meta = cd)
}

seus <- list(); qc_rows <- list()
for (s in sample_tab$sample) {
  cat("\nLoading", s, "...\n")
  l <- load_sample(s); cd <- l$meta
  ann <- cd$openscpca_celltype_annotation
  is_t <- grepl(tumor_label_pattern, ann, ignore.case = TRUE) & !(cd$scDblFinder_class %in% "doublet")
  depth_all <- median(Matrix::colSums(l$counts))
  qc_rows[[s]] <- data.frame(sample = s, nuclei_total = nrow(cd), tumour_nuclei = sum(is_t), median_counts_all = depth_all,
                             median_counts_tumour = median(Matrix::colSums(l$counts[, is_t, drop = FALSE])),
                             portal_EWS_low_pct = round(100 * sum(grepl("EWS-low", ann) & is_t) / max(sum(is_t), 1), 1),
                             pct_ptprc_all = round(100 * mean(l$counts["PTPRC", ] > 0), 1))
  if (sum(is_t) < min_tumor_cells) { cat("  dropped: only", sum(is_t), "tumour nuclei\n"); next }
  m <- l$counts[, is_t, drop = FALSE]; m <- m[Matrix::rowSums(m) > 0, , drop = FALSE]
  o <- CreateSeuratObject(counts = m, meta.data = data.frame(portal_label = ann[is_t], infercnv = if ("infercnv_total_cnv" %in% names(cd)) cd$infercnv_total_cnv[is_t] else NA_real_, row.names = colnames(m)))
  o$sample <- s; o <- NormalizeData(o, verbose = FALSE)
  seus[[s]] <- o
}
qc <- left_join(sample_tab, bind_rows(qc_rows), by = "sample") %>%
  mutate(status = case_when(!sample %in% names(seus) ~ "dropped", median_counts_all < low_depth_cut ~ "low_depth", TRUE ~ "main"))
print(qc, row.names = FALSE); write.csv(qc, tout("tumour_sample_qc.csv"), row.names = FALSE)
main_samples <- qc$sample[qc$status == "main"]
cons_samples <- if (use_low_depth_in_consensus) qc$sample[qc$status %in% c("main", "low_depth")] else main_samples
cat("\nConsensus samples:", paste(cons_samples, collapse = ", "), "\n")

## ---- 2. fusion score and groups ---------------------------------------------------------------------------------------------
grp_fun <- function(score, strata, frac, min_n) {
  n <- ave(seq_along(strata), strata, FUN = length)
  r <- ave(score, strata, FUN = function(x) rank(x, ties.method = "random") / length(x))   # random ties: no bias by cell order
  ifelse(n < min_n, "mid", ifelse(r > 1 - frac, "high", ifelse(r <= frac, "low", "mid")))
}
score_rows <- list()
for (s in names(seus)) {
  o <- seus[[s]]; set.seed(dedup_ties_seed)
  a <- intersect(act_v2, rownames(o)); r <- intersect(rev_v2, rownames(o))
  if (length(a) < 4 || length(r) < 1) { cat(s, ": too few score genes detected, dropped\n"); seus[[s]] <- NULL; next }
  # low-depth libraries can fail with 24 expression bins: retry with fewer
  ams <- function(o, f, nm) tryCatch(AddModuleScore(o, features = list(f), name = nm, verbose = FALSE),
                                     error = function(e) AddModuleScore(o, features = list(f), name = nm, nbin = 10, ctrl = 30, verbose = FALSE))
  o <- ams(o, a, "Act"); o <- ams(o, r, "Rev")
  o$score_v2 <- o$Act1 - o$Rev1
  o$Phase <- tryCatch({
    o <- CellCycleScoring(o, s.features = intersect(cc.genes.updated.2019$s.genes, rownames(o)), g2m.features = intersect(cc.genes.updated.2019$g2m.genes, rownames(o)), verbose = FALSE)
    as.character(o$Phase) }, error = function(e) { cat(s, ": cell-cycle scoring failed, phase not used\n"); rep("G1", ncol(o)) })
  o$depth_bin <- as.character(cut(o$nCount_RNA, quantile(o$nCount_RNA, 0:3 / 3), include.lowest = TRUE, labels = c("d1", "d2", "d3")))
  st_phase <- paste(o$Phase); st_pd <- paste(o$Phase, o$depth_bin)
  o$grp_phase <- grp_fun(o$score_v2, st_phase, frac, min_stratum)
  o$grp_pd    <- grp_fun(o$score_v2, st_pd, frac, min_stratum)
  o$group <- if (depth_match) o$grp_pd else o$grp_phase
  tied <- max(table(round(o$score_v2, 8))) / ncol(o)
  g <- o$group
  score_rows[[s]] <- data.frame(sample = s, nuclei = ncol(o), n_high = sum(g == "high"), n_low = sum(g == "low"),
    frac_tied_at_modal_score = round(tied, 3), cor_score_logdepth = round(cor(o$score_v2, log10(o$nCount_RNA), method = "spearman"), 2),
    median_counts_high = median(o$nCount_RNA[g == "high"]), median_counts_low = median(o$nCount_RNA[g == "low"]),
    median_counts_high_phaseonly = median(o$nCount_RNA[o$grp_phase == "high"]), median_counts_low_phaseonly = median(o$nCount_RNA[o$grp_phase == "low"]))
  seus[[s]] <- o
}
score_qc <- bind_rows(score_rows); print(score_qc, row.names = FALSE); write.csv(score_qc, tout("tumour_score_groups_qc.csv"), row.names = FALSE)
cat("median_counts_*_phaseonly show how much depth would differ between groups WITHOUT depth matching.\n")

# per-nucleus table for the follow-up script (06): fusion score, phase, depth bin, group
cell_tab <- bind_rows(lapply(names(seus), function(s) { o <- seus[[s]]; data.frame(cell = colnames(o), sample = s, score_v2 = o$score_v2, Phase = o$Phase,
  depth_bin = o$depth_bin, group = o$group, grp_phase = o$grp_phase, portal_label = o$portal_label, nCount = o$nCount_RNA) }))
write.csv(cell_tab, tout("tumour_cell_groups.csv"), row.names = FALSE)

# agreement with the portal's own labels (concordance, not independent validation: the portal definition of EWS-high / EWS-low is not known to me)
lab_rows <- lapply(names(seus), function(s) {
  o <- seus[[s]]; lab <- ifelse(grepl("EWS-high", o$portal_label), "portal_high", ifelse(grepl("EWS-low", o$portal_label), "portal_low", NA))
  ok <- !is.na(lab) & !grepl(",", o$portal_label); n1 <- sum(lab[ok] == "portal_high"); n0 <- sum(lab[ok] == "portal_low")
  auc <- if (n1 >= 5 && n0 >= 5) { rk <- rank(o$score_v2[ok]); (sum(rk[lab[ok] == "portal_high"]) - n1 * (n1 + 1) / 2) / (n1 * n0) } else NA
  data.frame(sample = s, n_portal_high = n1, n_portal_low = n0, AUC_score_high_vs_low = round(auc, 3),
             pct_our_high_labelled_portal_high = round(100 * mean(lab[o$group == "high" & ok] == "portal_high"), 1),
             pct_our_low_labelled_portal_low = round(100 * mean(lab[o$group == "low" & ok] == "portal_low"), 1)) })
lab_tab <- bind_rows(lab_rows); print(lab_tab, row.names = FALSE); write.csv(lab_tab, tout("score_vs_portal_labels.csv"), row.names = FALSE)

## ---- 3. DE per sample -------------------------------------------------------------------------------------------------------
de_sample <- function(o, grp_col) {
  o$g <- o[[grp_col]][, 1]; o <- subset(o, cells = colnames(o)[o$g != "mid"]); Idents(o) <- "g"
  if (sum(o$g == "high") < min_group_cells || sum(o$g == "low") < min_group_cells) return(NULL)
  d <- FindMarkers(o, ident.1 = "high", ident.2 = "low", test.use = "wilcox", min.pct = de_min_pct, logfc.threshold = 0); d$gene <- rownames(d); d
}
de_main <- bind_rows(lapply(names(seus), function(s) { cat("DE", s, "...\n"); d <- de_sample(seus[[s]], "group"); if (!is.null(d)) mutate(d, sample = s) }))
write.csv(de_main, tout("DE_tumour_per_sample.csv"), row.names = FALSE)
if (depth_match) {
  de_ph <- bind_rows(lapply(names(seus), function(s) { d <- de_sample(seus[[s]], "grp_phase"); if (!is.null(d)) mutate(d, sample = s) }))
  write.csv(de_ph, tout("DE_tumour_per_sample_phase_only_sensitivity.csv"), row.names = FALSE)
}
de_samples_ok <- unique(de_main$sample)

## ---- 3b. paired pseudobulk, patient = replicate ----------------------------------------------------------------------------
pb_res <- list()
run_pb <- function(samples, label) {
  if (!requireNamespace("edgeR", quietly = TRUE) || !requireNamespace("limma", quietly = TRUE)) { cat("edgeR / limma not installed: pseudobulk skipped\n"); return(NULL) }
  pat <- setNames(qc$patient, qc$sample); cols <- list()
  for (s in intersect(samples, names(seus))) {
    o <- seus[[s]]; for (gp in c("high", "low")) { cells <- colnames(o)[o$group == gp]
      if (length(cells)) cols[[paste(pat[s], gp, sep = "|")]] <- c(cols[[paste(pat[s], gp, sep = "|")]], list(Matrix::rowSums(GetAssayData(o, layer = "counts")[, cells, drop = FALSE]))) }
  }
  genes <- Reduce(intersect, lapply(unlist(cols, recursive = FALSE), names))
  M <- sapply(cols, function(l) Reduce(`+`, lapply(l, function(v) v[genes])))
  info <- data.frame(id = colnames(M), patient = sub("\\|.*", "", colnames(M)), group = factor(sub(".*\\|", "", colnames(M)), levels = c("low", "high")))
  ok_p <- names(which(table(info$patient[!duplicated(info$id)]) == 2)); info <- info[info$patient %in% ok_p, ]; M <- M[, info$id, drop = FALSE]
  if (length(unique(info$patient)) < 3) { cat("pseudobulk", label, ": fewer than 3 patients, skipped\n"); return(NULL) }
  y <- edgeR::DGEList(M); y <- y[edgeR::filterByExpr(y, group = info$group), , keep.lib.sizes = FALSE]; y <- edgeR::calcNormFactors(y)
  des <- model.matrix(~ patient + group, data = info); v <- limma::voom(y, des, plot = FALSE)
  fit <- limma::eBayes(limma::lmFit(v, des)); tt <- limma::topTable(fit, coef = "grouphigh", number = Inf, sort.by = "none")
  data.frame(gene = rownames(tt), avg_log2FC = tt$logFC, p_val = tt$P.Value, p_val_adj = tt$adj.P.Val, n_patients = length(unique(info$patient)), set = label)
}
if (run_pseudobulk) {
  pb_main <- run_pb(intersect(main_samples, de_samples_ok), "main"); pb_all <- run_pb(intersect(qc$sample[qc$status != "dropped"], de_samples_ok), "all")
  pb_tab <- bind_rows(pb_main, pb_all); if (nrow(pb_tab)) write.csv(pb_tab, tout("DE_tumour_pseudobulk_by_patient.csv"), row.names = FALSE)
  cat("Pseudobulk: 'main' = patients with a well-sequenced library; with 3 patients the test has only 2 residual df, treat it as a consistency check.\n")
} else pb_tab <- NULL

## ---- 4. comparison with the cell lines --------------------------------------------------------------------------------------
cl_pool <- read.csv(find_file("DE_pooled_AllLines.csv")); cl_line <- read.csv(find_file("DE_per_line.csv"))
cl_sets <- c(list(AllLines = cl_pool), split(cl_line, cl_line$line))
sig_cl <- function(d) d %>% filter(p_val_adj < padj_cut, abs(avg_log2FC) >= fc_cut, !gene %in% markers8, !is_noncoding(gene))
cmp_one <- function(tum, cl, sample, scope) {
  t0 <- tum %>% filter(!gene %in% markers8, !is_noncoding(gene)); m <- inner_join(t0 %>% select(gene, tl = avg_log2FC, tp = p_val_adj), cl %>% select(gene, cl = avg_log2FC), by = "gene")
  s <- sig_cl(cl) %>% select(gene, cl = avg_log2FC) %>% inner_join(t0 %>% select(gene, tl = avg_log2FC, tp = p_val_adj), by = "gene")
  up <- s %>% filter(cl > 0); dn <- s %>% filter(cl < 0)
  bt <- function(k, n) if (n >= 10) signif(binom.test(k, n, 0.5)$p.value, 3) else NA
  data.frame(sample = sample, scope = scope, genes_compared = nrow(m), spearman_log2FC = round(cor(m$tl, m$cl, method = "spearman"), 3),
             cl_sig_genes_in_tumour = nrow(s), pct_same_sign = round(100 * mean(sign(s$tl) == sign(s$cl)), 1), p_binom_same_sign = bt(sum(sign(s$tl) == sign(s$cl)), nrow(s)),
             cl_up_n = nrow(up), pct_same_sign_up = round(100 * mean(up$tl > 0), 1), cl_down_n = nrow(dn), pct_same_sign_down = round(100 * mean(dn$tl < 0), 1),
             pct_same_sign_and_tumour_sig = round(100 * mean(sign(s$tl) == sign(s$cl) & s$tp < padj_cut), 1))
}
tumour_tabs <- c(split(de_main, de_main$sample), if (!is.null(pb_tab) && nrow(pb_tab)) { sp <- split(pb_tab, pb_tab$set); setNames(sp, paste0("pseudobulk_", names(sp))) })
cmp_all <- bind_rows(lapply(names(tumour_tabs), function(tn) bind_rows(lapply(names(cl_sets), function(sc) cmp_one(tumour_tabs[[tn]], cl_sets[[sc]], tn, sc)))))
write.csv(cmp_all, tout("tumour_vs_cellline_comparison.csv"), row.names = FALSE)
cat("\nTumour vs cell-line agreement (scope = AllLines pooled):\n"); print(cmp_all %>% filter(scope == "AllLines"), row.names = FALSE)
cat("Chance level for pct_same_sign is 50. Pairs with scope = one line show which cell line each tumour resembles most.\n")

# signature enrichment: do the cell-line fusion-high and fusion-low genes sit at the matching ends of each tumour ranking?
if (requireNamespace("fgsea", quietly = TRUE)) {
  sg <- sig_cl(cl_pool); top_n <- 150
  sets <- list(CL_up_with_fusion = head(sg$gene[order(-sg$avg_log2FC)][sg$avg_log2FC[order(-sg$avg_log2FC)] > 0], top_n),
               CL_down_with_fusion = head(sg$gene[order(sg$avg_log2FC)][sg$avg_log2FC[order(sg$avg_log2FC)] < 0], top_n))
  gs <- bind_rows(lapply(names(tumour_tabs), function(tn) { d <- tumour_tabs[[tn]] %>% filter(!gene %in% markers8, !is_noncoding(gene)); st <- setNames(d$avg_log2FC, d$gene); st <- st[!duplicated(names(st))]
    st <- st + rnorm(length(st), 0, 1e-8)
    r <- fgsea::fgseaMultilevel(sets, st, minSize = 15, maxSize = 500); data.frame(sample = tn, pathway = r$pathway, NES = round(r$NES, 2), padj = signif(r$padj, 3), size = r$size) }))
  write.csv(gs, tout("tumour_signature_enrichment.csv"), row.names = FALSE); cat("\nCell-line signature enrichment in each tumour ranking (NES > 0 for the fusion-up set and < 0 for the fusion-down set = replication):\n"); print(gs, row.names = FALSE)
} else cat("fgsea not installed: signature enrichment skipped\n")

# gene-by-gene replication (every gene tested in the tumours)
w <- de_main %>% filter(sample %in% cons_samples) %>% filter(!gene %in% markers8) %>%
  group_by(gene) %>% summarise(n_samples = n(), mean_log2FC = mean(avg_log2FC), n_pos = sum(avg_log2FC > 0), n_neg = sum(avg_log2FC < 0), n_sig_samples = sum(p_val_adj < padj_cut), .groups = "drop")
cl_ref <- cl_pool %>% transmute(gene, cl_log2FC = avg_log2FC, cl_padj = p_val_adj)
cons <- w %>% left_join(cl_ref, by = "gene") %>% mutate(
  need = ceiling(line_frac * length(cons_samples)), tumour_dir = ifelse(mean_log2FC > 0, "higher_with_fusion", "lower_with_fusion"),
  same_sign_samples = ifelse(mean_log2FC > 0, n_pos, n_neg),
  consistent_across_tumours = n_samples >= min(3, length(cons_samples)) & same_sign_samples >= need & abs(mean_log2FC) >= rep_min_lfc,   # tested in every consensus sample (a gene seen in 2 samples can be "2 of 2" by chance)
  cell_line_sig = !is.na(cl_padj) & cl_padj < padj_cut & abs(cl_log2FC) >= fc_cut,
  replicates_cell_line = consistent_across_tumours & cell_line_sig & sign(mean_log2FC) == sign(cl_log2FC))
if (!is.null(pb_tab) && nrow(pb_tab)) cons <- cons %>% left_join(pb_tab %>% filter(set == "main") %>% select(gene, pb_log2FC = avg_log2FC, pb_padj = p_val_adj), by = "gene")
write.csv(cons %>% arrange(desc(replicates_cell_line), desc(abs(mean_log2FC))), tout("tumour_DE_consensus_all_genes.csv"), row.names = FALSE)
cat("\nCell-line-significant genes that replicate in the tumours:", sum(cons$replicates_cell_line, na.rm = TRUE), "of", sum(cons$cell_line_sig, na.rm = TRUE), "tested\n")
cat("Tumour-consistent genes with NO cell-line signal (candidates specific to patient tumours):", sum(cons$consistent_across_tumours & !cons$cell_line_sig, na.rm = TRUE), "\n")

# genes the data select: cell-line genes that replicate in the tumours, strongest consistent tumour effect first
top_rep <- cons %>% filter(replicates_cell_line) %>% arrange(desc(abs(mean_log2FC)))
top_up <- head(top_rep$gene[top_rep$mean_log2FC > 0], n_heat); top_dn <- head(top_rep$gene[top_rep$mean_log2FC < 0], n_heat)
top_gene_set <- c(top_up, top_dn)
cat("\nStrongest replicating genes (tumour mean log2FC across consensus samples; cl_log2FC = cell lines):\n")
print(as.data.frame(top_rep %>% head(30) %>% select(gene, tumour_dir, mean_log2FC, same_sign_samples, n_samples, cl_log2FC) %>% mutate(across(where(is.numeric), ~ round(.x, 2)))), row.names = FALSE)

# comparison with script 04: the best-supported cell-line candidates (3 evidence points), looked up in the tumour results after the fact
cf <- find_file("target_candidates_ranked.csv", required = FALSE)
if (!is.na(cf)) {
  cr <- read.csv(cf); cand_meta <- cr %>% select(any_of(c("gene", "evidence_points", "state", "druggable"))); cand_genes <- unique(cr$gene[cr$evidence_points >= 3])
  wide <- de_main %>% filter(gene %in% cand_genes) %>% mutate(v = sprintf("%.2f%s", avg_log2FC, ifelse(p_val_adj < padj_cut, "*", ""))) %>% select(gene, sample, v) %>% tidyr::pivot_wider(names_from = sample, values_from = v)
  cand_tab <- data.frame(gene = cand_genes) %>% left_join(cons %>% select(gene, n_samples, mean_log2FC, same_sign_samples, cl_log2FC, cl_sig = cell_line_sig, replicates_cell_line, any_of(c("pb_log2FC", "pb_padj"))), by = "gene") %>%
    left_join(wide, by = "gene") %>% left_join(cand_meta, by = "gene")
  write.csv(cand_tab, tout("tumour_candidate_replication.csv"), row.names = FALSE)
  cat("\nScript 04 candidates (3 evidence points) that replicate in the tumours:", sum(cand_tab$replicates_cell_line, na.rm = TRUE), "of", nrow(cand_tab), "\n")
} else cat("target_candidates_ranked.csv not found: comparison with the script 04 candidates skipped.\n")

## ---- 5. TEAD1 / mesenchymal programme by site and disease timing (descriptive; hypothesis-driven, off by default) -----------------
if (run_targeted_checks) {
tf <- intersect(c("TEAD1", "TEAD2", "TEAD3", "TEAD4", "YAP1", "WWTR1", "CCN1", "CCN2", "FOSL1", "FLI1"), unique(unlist(lapply(seus, rownames))))
tead <- bind_rows(lapply(names(seus), function(s) { o <- seus[[s]]; X <- GetAssayData(o, layer = "data"); bind_rows(lapply(intersect(tf, rownames(X)), function(g) {
  x <- as.numeric(X[g, ]); ok <- o$group != "mid"
  data.frame(sample = s, gene = g, pct_detected = round(100 * mean(x > 0), 1), mean_lognorm = round(mean(x), 3),
             spearman_with_score = round(suppressWarnings(cor(x, o$score_v2, method = "spearman")), 3),
             spearman_with_score_within_depth = round(suppressWarnings(mean(sapply(split(seq_along(x), o$depth_bin), function(i) cor(x[i], o$score_v2[i], method = "spearman")))), 3),
             pct_in_low_group = round(100 * mean(x[o$group == "low"] > 0), 1), pct_in_high_group = round(100 * mean(x[o$group == "high"] > 0), 1)) })) }))
tead <- left_join(tead, qc %>% select(sample, patient, timing, site_type, tissue, status, portal_EWS_low_pct), by = "sample")
write.csv(tead, tout("TEAD1_and_pathway_by_sample.csv"), row.names = FALSE)
cat("\nTEAD1 per sample:\n"); print(tead %>% filter(gene == "TEAD1") %>% select(sample, timing, site_type, tissue, status, portal_EWS_low_pct, pct_detected, spearman_with_score, spearman_with_score_within_depth), row.names = FALSE)
cat("Interpretation: spearman_with_score < 0 means TEAD1 is higher in fusion-low nuclei, as in the cell lines. Across-sample comparisons of pct_detected are confounded by depth\n",
    "(S490-S493 are 5-10x deeper); the within-sample association is the evidence that carries over. Primary vs metastasis rests on 2 patients and is descriptive only.\n", sep = "")
}

## ---- figures ---------------------------------------------------------------------------------------------------------------
lab_genes <- unique(c(head(top_up, n_label), head(top_dn, n_label)))        # chosen by the data, not by hand
sc_df <- bind_rows(lapply(intersect(names(tumour_tabs), c(main_samples, "pseudobulk_main")), function(tn) {
  d <- tumour_tabs[[tn]] %>% filter(!gene %in% markers8, !is_noncoding(gene)) %>% select(gene, tl = avg_log2FC); inner_join(d, cl_pool %>% select(gene, cl = avg_log2FC), by = "gene") %>% mutate(sample = tn) }))
if (nrow(sc_df)) {
  p <- ggplot(sc_df, aes(cl, tl)) + geom_hline(yintercept = 0, colour = "grey80") + geom_vline(xintercept = 0, colour = "grey80") + geom_point(size = 0.4, alpha = 0.35, colour = "grey40") +
    geom_point(data = sc_df %>% filter(gene %in% lab_genes), colour = "firebrick", size = 1.6) + geom_text(data = sc_df %>% filter(gene %in% lab_genes), aes(label = gene), size = 2.6, vjust = -0.6, colour = "firebrick", check_overlap = TRUE) +
    facet_wrap(~sample) + theme_bw(base_size = 10) + labs(x = "cell lines: log2FC fusion-high vs low (pooled)", y = "patient tumour nuclei: log2FC fusion-high vs low", title = "Do the cell-line fusion-state genes move the same way in patient tumours?")
  ggsave(file.path(fig_dir, "Fig5A_tumour_vs_cellline_log2FC.pdf"), p, width = 10, height = 6.5)
}
hm <- de_main %>% filter(gene %in% top_gene_set) %>% mutate(sample = factor(sample, levels = qc$sample)) %>% bind_rows(cl_pool %>% filter(gene %in% top_gene_set) %>% mutate(sample = "cell lines (pooled)"))
if (nrow(hm)) {
  hm$gene <- factor(hm$gene, levels = rev(intersect(top_gene_set, unique(hm$gene)))); hm$star <- ifelse(hm$p_val_adj < padj_cut, "*", "")
  ph <- ggplot(hm, aes(sample, gene, fill = avg_log2FC)) + geom_tile(colour = "white") + geom_text(aes(label = star), size = 4) + scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", limits = c(-1, 1), oob = scales::squish, name = "log2FC\nhigh vs low") +
    theme_minimal(base_size = 10) + theme(axis.text.x = element_text(angle = 45, hjust = 1)) + labs(x = NULL, y = NULL, title = "Strongest replicating genes: fusion-high vs fusion-low, per tumour library", subtitle = "Top genes by consistent tumour effect that also change in the cell lines; * FDR < 0.05 within the library; low-depth libraries (S494-S496) are noisy")
  ggsave(file.path(fig_dir, "Fig5B_top_replicating_genes_by_tumour.pdf"), ph, width = 8, height = 7)
}

cat("\nDone. Files in", tum_dir, ": tumour_sample_qc.csv, tumour_score_groups_qc.csv, score_vs_portal_labels.csv, DE_tumour_per_sample.csv,",
    "DE_tumour_per_sample_phase_only_sensitivity.csv, DE_tumour_pseudobulk_by_patient.csv, tumour_vs_cellline_comparison.csv, tumour_signature_enrichment.csv,",
    "tumour_DE_consensus_all_genes.csv, tumour_candidate_replication.csv, tumour_cell_groups.csv (read by 06); figures Fig5A, Fig5B in", fig_dir, "\n")
