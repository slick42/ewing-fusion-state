# 02_atac_analysis.R
# scATAC-seq side of the project. Uses the groups already made by 01_rna_de_enrichment.R (cell_groups.csv); it doesn't rebuild the score
# or the cell-cycle matching, so the two scripts cannot drift apart. Run 01 first.
#
#   1. Load all_parents_seurat.rds (RNA, motif and ATAC assays), attach the saved groups
#   2. ATAC quality, fusion-high vs fusion-low cells inside each line (a confound check: depth, nucleosome ratio, TSS enrichment)
#   3. Motif activity (chromVAR z-scores) per line for EVERY motif, fusion-high vs fusion-low, combined across lines; per-state means per line
#      for the oncoplot; optional check of ChEA3 transcription factors against their motifs
#   4. Differential accessibility (peaks) per line, linked to genes by proximity, compared with RNA in the same cells; fusion groups
#      (all lines and each genotype group as an independent test) and the knockdown object; GC-matched motif enrichment in the DA peaks
#


source("config.R")
suppressPackageStartupMessages({ library(Seurat); library(Matrix); library(dplyr); library(tidyr) })
set.seed(42)

run_qc          <- TRUE    # section 2
run_motif_activity <- TRUE # section 3
run_da          <- TRUE    # section 4, fusion design
run_da_knockdown <- TRUE   # section 4, knockdown design (needs knockdown_seurat.rds)
out <- function(f) file.path(output_dir, f)

# ChEA3 integrated mean-rank tables for the optional TF-vs-motif check (section 3). Put them in output_dir, or leave missing to skip.
chea3_files <- c(higher = "Integrated_meanRank_allLinesHigher.tsv", lower = "Integrated_meanRank_allLinesLower.tsv")
top_n_chea3 <- 100; min_libs <- 3; need_chip <- TRUE

# differential accessibility
min_pct_peak <- 0.02       # a peak must be detected in >= this fraction of cells of either group
depth_match  <- TRUE       # downsample high/low to the same distribution of ATAC depth (10 bins) before testing
da_delta_cut <- 0.03       # minimum |change| (difference of mean log1p depth-normalised counts) to call a peak DA
fdr_cut      <- padj_cut
min_pct_gene <- 0.05; rna_lfc_cut <- fc_cut
promoter_bp  <- 2000; max_dist_bp <- 50000      # peak-gene proximity: promoter = within +/- promoter_bp of a TSS; proximal = nearest TSS within max_dist_bp
gtf_path <- NULL           # optional hg38 GTF if EnsDb.Hsapiens.v86 is not installed
do_motifs <- TRUE; min_motif_peaks <- 200; bg_mult <- 5
score_genes <- markers8    # flagged (is_marker), not hidden: RNA agreement at the score genes is circular

## =============================================================================================================================
## 1. Load and attach the saved groups
## =============================================================================================================================
grp_tab <- read.csv(find_file("cell_groups.csv"), stringsAsFactors = FALSE)
grp_tab <- grp_tab[grp_tab$cell_line %in% ews_lines, ]
cat("cell_groups.csv:", nrow(grp_tab), "cells;", sum(grp_tab$group == "high"), "high,", sum(grp_tab$group == "low"), "low\n")

get_counts <- function(o, assay) {
  tryCatch(GetAssayData(o, assay = assay, layer = "counts"), error = function(e) GetAssayData(o, assay = assay, slot = "counts"))
}
seu <- readRDS(file.path(data_dir, all_parents_file))
DefaultAssay(seu) <- gex                                   # must come first: the default assay cannot be deleted
for (a in setdiff(Assays(seu), c(gex, mot, atac))) seu[[a]] <- NULL
gc()
seu <- subset(seu, cells = intersect(colnames(seu), grp_tab$cell)); gc()
miss <- setdiff(grp_tab$cell, colnames(seu)); if (length(miss)) cat("WARNING:", length(miss), "cells in cell_groups.csv are not in the object\n")
grp_tab <- grp_tab[match(colnames(seu), grp_tab$cell), ]
seu$group <- grp_tab$group; seu$cell_line <- grp_tab$cell_line
meta <- seu@meta.data; meta$cell <- rownames(meta); meta$cell_line <- as.character(meta$cell_line)
d <- meta[meta$group %in% c("high", "low"), ]
cat("\nCells per line and group:\n"); print(table(line = d$cell_line, group = d$group))
mm <- as.matrix(GetAssayData(seu, assay = mot, layer = "data"))[, d$cell]
cat("MotifMatrix:", nrow(mm), "motifs x", ncol(mm), "cells; range", signif(range(mm), 3), "\n")
atac_counts <- get_counts(seu, atac); depth_all <- setNames(Matrix::colSums(atac_counts), colnames(atac_counts))
seu <- NormalizeData(seu, assay = gex)
rna_data <- GetAssayData(seu, assay = gex, layer = "data")
rm(seu); gc()
grp_fusion <- lapply(split(d, d$cell_line), function(x) list(high = x$cell[x$group == "high"], low = x$cell[x$group == "low"]))

## =============================================================================================================================
## 2. ATAC quality, fusion-high vs fusion-low inside each line (large gaps would be a confound)
## =============================================================================================================================
if (run_qc) {
  qc_cols <- intersect(c("nFrags", "NucleosomeRatio", "TSSEnrichment"), names(d))
  if (length(qc_cols)) {
    conf <- bind_rows(lapply(split(d, d$cell_line), function(x) {
      r <- data.frame(cell_line = x$cell_line[1])
      for (cn in qc_cols) { v <- if (cn == "nFrags") log10(x[[cn]] + 1) else x[[cn]]
        r[[paste0(cn, "_high")]] <- round(median(v[x$group == "high"], na.rm = TRUE), 3)
        r[[paste0(cn, "_low")]]  <- round(median(v[x$group == "low"],  na.rm = TRUE), 3) }
      r }))
    cat("\nATAC quality (median; nFrags as log10), fusion-high vs fusion-low:\n"); print(conf, row.names = FALSE)
    write.csv(conf, out("atac_qc_high_vs_low.csv"), row.names = FALSE)
  } else cat("\nNo nFrags / NucleosomeRatio / TSSEnrichment columns in the metadata: QC check skipped.\n")
}

## =============================================================================================================================
## 3. Motif activity, fusion-high vs fusion-low, every motif, each line on its own
## =============================================================================================================================
if (run_motif_activity) {
per_line <- bind_rows(lapply(unique(d$cell_line), function(l) {
  x <- d[d$cell_line == l, ]; hi <- x$group == "high"
  if (sum(hi) < min_cells_line || sum(!hi) < min_cells_line) return(NULL)
  Z <- mm[, x$cell, drop = FALSE]
  n1 <- sum(hi); n0 <- sum(!hi)
  m1 <- rowMeans(Z[, hi, drop = FALSE]); m0 <- rowMeans(Z[, !hi, drop = FALSE])
  v1 <- rowSums((Z[, hi, drop = FALSE] - m1)^2) / (n1 - 1); v0 <- rowSums((Z[, !hi, drop = FALSE] - m0)^2) / (n0 - 1)
  sp <- sqrt(((n1 - 1) * v1 + (n0 - 1) * v0) / (n1 + n0 - 2))
  dd <- (m1 - m0) / sp
  p <- apply(Z, 1, function(v) suppressWarnings(wilcox.test(v[hi], v[!hi], exact = FALSE)$p.value))
  # depth-adjusted effect: remove the linear effect of log10 fragments within this line, then repeat the effect size
  depth_cov <- if ("nFrags" %in% names(x)) log10(x$nFrags + 1) else log10(depth_all[x$cell] + 1)
  X <- cbind(1, depth_cov)
  R <- t(Z) - X %*% solve(crossprod(X), crossprod(X, t(Z))); R <- t(R)
  r1 <- rowMeans(R[, hi, drop = FALSE]); r0 <- rowMeans(R[, !hi, drop = FALSE])
  rv1 <- rowSums((R[, hi, drop = FALSE] - r1)^2) / (n1 - 1); rv0 <- rowSums((R[, !hi, drop = FALSE] - r0)^2) / (n0 - 1)
  rsp <- sqrt(((n1 - 1) * rv1 + (n0 - 1) * rv0) / (n1 + n0 - 2))
  data.frame(motif = rownames(Z), cell_line = l, n_high = n1, n_low = n0, mean_high = m1, mean_low = m0,
             d = dd, p = p, d_adj = (r1 - r0) / rsp, row.names = NULL)
}))
write.csv(per_line, out("motif_fusion_perline_all.csv"), row.names = FALSE)
# per-state means per line (used by the high-only / low-only oncoplots in 03_figures.R)
write.csv(per_line[, c("cell_line", "motif", "mean_high", "mean_low")], out("motif_state_by_line.csv"), row.names = FALSE)

# combine across lines: each line counts once
summ <- per_line %>% group_by(motif) %>%
  summarise(n_lines = n(), mean_d = mean(d), mean_d_adj = mean(d_adj),
            n_lines_pos = sum(d > 0), n_lines_neg = sum(d < 0),
            Z = sum(sign(d) * qnorm(1 - pmax(p, 1e-300) / 2)) / sqrt(n()), .groups = "drop") %>%
  mutate(p_combined = 2 * pnorm(-abs(Z)), fdr = p.adjust(p_combined, "BH"),
         n_lines_same_sign = pmax(n_lines_pos, n_lines_neg),
         consistent_all_lines = n_lines_same_sign == n_lines,
         adj_keeps_sign = sign(mean_d) == sign(mean_d_adj),
         direction = ifelse(mean_d > 0, "more open in fusion-high", "more open in fusion-low")) %>%
  arrange(desc(abs(mean_d)))
# motif clusters: motifs whose cell-level scores correlate > 0.9 are effectively the same signal
cl <- hclust(as.dist(1 - cor(t(mm))), "average"); summ$motif_cluster <- cutree(cl, h = 0.1)[summ$motif]
write.csv(summ, out("motif_fusion_summary_all.csv"), row.names = FALSE)

cat("\n=== Motifs most consistent across lines (all", nrow(summ), "motifs tested, none pre-selected) ===\n")
disc <- summ %>% filter(fdr < 0.05, n_lines_same_sign >= n_lines - 1, adj_keeps_sign)
cat("More open in fusion-high:\n"); print(as.data.frame(disc %>% filter(mean_d > 0) %>% head(20) %>%
  select(motif, mean_d, mean_d_adj, n_lines_pos, n_lines, fdr, motif_cluster)), row.names = FALSE)
cat("More open in fusion-low:\n"); print(as.data.frame(disc %>% filter(mean_d < 0) %>% head(20) %>%
  select(motif, mean_d, mean_d_adj, n_lines_neg, n_lines, fdr, motif_cluster)), row.names = FALSE)

# optional: do the ChEA3 transcription factors' motifs move the way ChEA3 predicts? (TF names come from the ChEA3 files, not from here)
chea3_paths <- vapply(chea3_files, function(f) find_file(f, required = FALSE), character(1))
if (all(!is.na(chea3_paths))) {
  read_chea3 <- function(f, nm) {
    x <- read.delim(f, check.names = FALSE, stringsAsFactors = FALSE)
    x$n_libs <- lengths(strsplit(x$Library, ";")); x$has_chip <- grepl("ChIP-seq", x$Library)
    x$n_input_genes <- vapply(strsplit(ifelse(is.na(x$Overlapping_Genes), "", x$Overlapping_Genes), ","), function(v) sum(nzchar(v)), numeric(1))
    x$list <- nm; x[, c("list", "Rank", "TF", "Score", "n_libs", "has_chip", "n_input_genes")]
  }
  ch <- bind_rows(Map(read_chea3, chea3_paths, names(chea3_paths)))
  ch <- ch %>% filter(Rank <= top_n_chea3, n_libs >= min_libs, !need_chip | has_chip)
  has_token <- function(motif, tf) {   # tf must appear as a whole token in the motif name
    m <- gregexpr(toupper(tf), toupper(motif), fixed = TRUE)[[1]]
    if (m[1] == -1) return(FALSE)
    L <- nchar(tf); n <- nchar(motif)
    any(vapply(m, function(s) {
      b <- if (s > 1) substr(motif, s - 1, s - 1) else ""; a <- if (s + L <= n) substr(motif, s + L, s + L) else ""
      !grepl("[A-Za-z0-9]", b) && !grepl("[A-Za-z0-9]", a) }, logical(1)))
  }
  motifs <- summ$motif
  mt <- bind_rows(lapply(seq_len(nrow(ch)), function(i) {
    hit <- motifs[vapply(motifs, has_token, logical(1), tf = ch$TF[i])]
    if (!length(hit)) return(NULL)
    data.frame(ch[i, ], motif = hit, row.names = NULL) }))
  fusion_motifs <- motifs[grepl("FLI1|EWSR1", motifs, ignore.case = TRUE)]
  chk <- mt %>% left_join(summ, by = "motif") %>%
    mutate(expected_sign = ifelse(list == "lower", -1, 1), agrees_with_chea3 = sign(mean_d) == expected_sign,
           lines_agreeing = ifelse(expected_sign > 0, n_lines_pos, n_lines_neg)) %>%
    select(list, TF, chea3_rank = Rank, n_libs, n_input_genes, motif, mean_d, mean_d_adj, lines_agreeing, n_lines,
           agrees_with_chea3, fdr, motif_cluster, direction) %>% arrange(list, desc(agrees_with_chea3), chea3_rank)
  write.csv(chk, out("motif_fusion_chea3_tfs.csv"), row.names = FALSE)
  cat("\n=== ChEA3 TFs: does the motif move the way ChEA3 predicts? ===\n")
  print(chk %>% group_by(list) %>% summarise(tfs = n(), agree = sum(agrees_with_chea3), pct = round(100 * mean(agrees_with_chea3), 1)))
  cat("Positive control (the fusion's own motif):\n")
  print(as.data.frame(summ %>% filter(motif %in% fusion_motifs) %>% select(motif, mean_d, n_lines_pos, n_lines, fdr, direction)), row.names = FALSE)
} else cat("\nChEA3 tables not found in output_dir; TF-vs-motif check skipped.\n")
}  # end motif activity

## =============================================================================================================================
## 4. Differential accessibility (peaks), linked to genes by proximity, compared with RNA in the same cells
##    For each line: peaks detected in >= min_pct_peak of cells in either group are tested (Wilcoxon, depth-normalised, optional depth
##    matching); RNA is tested in the same cells; each peak is linked to genes (promoter +/- promoter_bp, or nearest TSS within
##    max_dist_bp); per gene we ask whether accessibility moves the same way as RNA. Positive = more in fusion-high (or shNS).
##    Proximity is not regulation; ATAC counts are tiny integers (0-4), so a per-line change is a shift in detection frequency.
## =============================================================================================================================
need <- function(pkg, how) if (!requireNamespace(pkg, quietly = TRUE)) stop("Package '", pkg, "' is needed. Install: ", how, call. = FALSE)
if (run_da || run_da_knockdown) {
need("presto", 'remotes::install_github("immunogenomics/presto")')
need("GenomicRanges", 'BiocManager::install("GenomicRanges")')
## ---- gene annotation: one row per (gene, TSS) ---------------------------------------------------------
get_tss <- function() {
  suppressPackageStartupMessages(library(GenomicRanges))
  if (requireNamespace("EnsDb.Hsapiens.v86", quietly = TRUE) && requireNamespace("ensembldb", quietly = TRUE)) {
    tx <- ensembldb::transcripts(EnsDb.Hsapiens.v86::EnsDb.Hsapiens.v86, columns = c("gene_name"))
    GenomeInfoDb::seqlevelsStyle(tx) <- "UCSC"
    tx <- tx[as.character(seqnames(tx)) %in% paste0("chr", c(1:22, "X", "Y"))]
    tss <- GRanges(seqnames(tx), IRanges(ifelse(as.character(strand(tx)) == "-", end(tx), start(tx)), width = 1),
                   strand = strand(tx), gene = tx$gene_name)
  } else if (!is.null(gtf_path)) {
    need("rtracklayer", 'BiocManager::install("rtracklayer")')
    g <- rtracklayer::import(gtf_path); g <- g[g$type == "transcript"]
    GenomeInfoDb::seqlevelsStyle(g) <- "UCSC"
    g <- g[as.character(seqnames(g)) %in% paste0("chr", c(1:22, "X", "Y"))]
    nm <- if (!is.null(g$gene_name)) g$gene_name else g$gene_id
    tss <- GRanges(seqnames(g), IRanges(ifelse(as.character(strand(g)) == "-", end(g), start(g)), width = 1),
                   strand = strand(g), gene = nm)
  } else stop("Need EnsDb.Hsapiens.v86 (BiocManager::install('EnsDb.Hsapiens.v86')) or set gtf_path to an hg38 GTF.", call. = FALSE)
  tss <- tss[!is.na(tss$gene) & tss$gene != ""]
  tss <- tss[!duplicated(paste(seqnames(tss), start(tss), tss$gene))]
  tss
}
tss_gr <- get_tss()
cat("TSS annotation:", length(tss_gr), "TSS,", length(unique(tss_gr$gene)), "genes\n")

parse_peaks <- function(p) {
  m <- regmatches(p, regexec("^(chr[^:_-]+)[-:_]([0-9]+)[-:_]([0-9]+)$", p))
  ok <- lengths(m) == 4
  if (mean(ok) < 0.9) stop("Peak names do not look like chr-start-end. First names: ", paste(head(p, 3), collapse = ", "), call. = FALSE)
  d <- data.frame(peak = p[ok], chr = sapply(m[ok], `[`, 2), start = as.integer(sapply(m[ok], `[`, 3)),
                  end = as.integer(sapply(m[ok], `[`, 4)), stringsAsFactors = FALSE)
  d <- d[d$chr %in% paste0("chr", c(1:22, "X", "Y")), ]
  GRanges(d$chr, IRanges(d$start, d$end), peak = d$peak)
}

# peak -> gene links for a set of peaks
link_peaks <- function(peak_gr) {
  prom <- promoters(tss_gr, upstream = promoter_bp, downstream = promoter_bp)
  ov <- findOverlaps(peak_gr, prom)
  l_prom <- data.frame(peak = peak_gr$peak[queryHits(ov)], gene = tss_gr$gene[subjectHits(ov)], mode = "promoter")
  nr <- distanceToNearest(peak_gr, tss_gr)
  nr <- nr[mcols(nr)$distance <= max_dist_bp]
  l_prox <- data.frame(peak = peak_gr$peak[queryHits(nr)], gene = tss_gr$gene[subjectHits(nr)], mode = "proximal",
                       dist = mcols(nr)$distance)
  l_prox$dist[is.na(l_prox$dist)] <- NA
  l_prom$dist <- NA_real_
  rbind(unique(l_prom), unique(l_prox))
}

## ---- helpers -------------------------------------------------------------------------------------------

match_depth_cells <- function(h, l, depth, nb = 10) {
  both <- c(h, l); br <- unique(quantile(depth[both], probs = seq(0, 1, length.out = nb + 1)))
  if (length(br) < 3) return(list(h = h, l = l))
  bh <- cut(depth[h], br, include.lowest = TRUE); bl <- cut(depth[l], br, include.lowest = TRUE)
  hh <- character(0); ll <- character(0)
  for (b in levels(bh)) {
    ih <- h[bh == b]; il <- l[bl == b]; n <- min(length(ih), length(il))
    if (n > 0) { hh <- c(hh, sample(ih, n)); ll <- c(ll, sample(il, n)) }
  }
  list(h = hh, l = ll)
}

# peaks: counts (peaks x cells), RNA: data layer (genes x cells)
test_line <- function(atac_counts, depth, rna_data, h, l) {
  if (depth_match) { mm <- match_depth_cells(h, l, depth); h <- mm$h; l <- mm$l }
  y <- factor(c(rep("high", length(h)), rep("low", length(l))), levels = c("high", "low"))
  cells <- c(h, l)
  # ATAC
  X <- atac_counts[, cells]
  keep <- Matrix::rowMeans(X[, h] > 0) >= min_pct_peak | Matrix::rowMeans(X[, l] > 0) >= min_pct_peak
  X <- X[keep, , drop = FALSE]
  X <- X %*% Diagonal(x = 1e4 / depth[cells]); X@x <- log1p(X@x)
  pk <- presto::wilcoxauc(X, as.character(y)); pk <- pk[pk$group == "high", ]
  peak_tab <- data.frame(peak = pk$feature, delta = pk$logFC, auc = pk$auc, p = pk$pval, padj = pk$padj,
                         pct_high = pk$pct_in / 100, pct_low = pk$pct_out / 100, stringsAsFactors = FALSE)
  # RNA in the same cells
  R <- rna_data[, cells]
  gk <- Matrix::rowMeans(R[, h] > 0) >= min_pct_gene | Matrix::rowMeans(R[, l] > 0) >= min_pct_gene
  R <- R[gk, , drop = FALSE]
  rr <- presto::wilcoxauc(R, as.character(y)); rr <- rr[rr$group == "high", ]
  rna_tab <- data.frame(gene = rr$feature, rna_log2fc = log2(mean_expm1(R[, h]) + 1) - log2(mean_expm1(R[, l]) + 1),
                        rna_padj = rr$padj, stringsAsFactors = FALSE)
  list(peaks = peak_tab, rna = rna_tab, n_high = length(h), n_low = length(l))
}

gene_level <- function(peak_tab, links) {
  m <- merge(links, peak_tab[, c("peak", "delta", "padj")], by = "peak")
  if (nrow(m) == 0) return(data.frame())
  m %>% group_by(mode, gene) %>%
    summarise(n_peaks = n(), atac_delta = mean(delta), bi = which.min(padj), atac_best_delta = delta[bi],
              atac_min_padj = min(padj), .groups = "drop") %>% select(-bi) %>% as.data.frame()
}

## ---- run one design ------------------------------------------------------------------------------------
run_design <- function(label, atac_counts, rna_data, line_of_cell, grp, depth_all) {
  # grp: named list per line of list(high = cell ids, low = cell ids)
  peak_gr <- parse_peaks(rownames(atac_counts)); links <- link_peaks(peak_gr)
  cat("\n[", label, "] peaks:", length(peak_gr), " links:", table(links$mode)[["promoter"]], "promoter,",
      table(links$mode)[["proximal"]], "proximal\n")
  gene_tabs <- list(); conc <- list(); da_all <- list()
  for (ln in names(grp)) {
    h <- grp[[ln]]$high; l <- grp[[ln]]$low
    if (length(h) < 30 || length(l) < 30) { cat("  ", ln, ": too few cells (", length(h), "/", length(l), "), skipped\n"); next }
    res <- test_line(atac_counts, depth_all, rna_data, h, l)
    da_all[[ln]] <- res$peaks
    n_sig <- sum(res$peaks$padj < fdr_cut & abs(res$peaks$delta) >= da_delta_cut)
    cat(sprintf("  %-7s cells %d/%d  peaks tested %d  DA peaks %d (more open in high: %d, in low: %d)  genes tested %d\n", ln,
                res$n_high, res$n_low, nrow(res$peaks), n_sig,
                sum(res$peaks$padj < fdr_cut & res$peaks$delta >= da_delta_cut),
                sum(res$peaks$padj < fdr_cut & res$peaks$delta <= -da_delta_cut), nrow(res$rna)))
    gl <- gene_level(res$peaks, links)
    if (nrow(gl) == 0) next
    gt <- merge(gl, res$rna, by = "gene")
    gt$rna_sig <- gt$rna_padj < fdr_cut & abs(gt$rna_log2fc) >= rna_lfc_cut
    gt$atac_sig <- gt$atac_min_padj < fdr_cut & abs(gt$atac_best_delta) >= da_delta_cut
    gt$concordant <- gt$rna_sig & gt$atac_sig & sign(gt$rna_log2fc) == sign(gt$atac_best_delta)
    gt$cell_line <- ln; gt$design <- label; gt$is_marker <- gt$gene %in% score_genes
    gene_tabs[[ln]] <- gt
    for (md in unique(gt$mode)) {
      g <- gt[gt$mode == md & !gt$is_marker, ]
      both <- g[g$rna_sig & g$atac_sig, ]
      nc <- sum(sign(both$rna_log2fc) == sign(both$atac_best_delta))
      conc[[paste(ln, md)]] <- data.frame(design = label, cell_line = ln, mode = md, n_genes = nrow(g),
        spearman_rna_vs_atac = suppressWarnings(cor(g$rna_log2fc, g$atac_delta, method = "spearman")),
        n_both_sig = nrow(both), n_same_sign = nc,
        binom_p = if (nrow(both) > 0) binom.test(nc, nrow(both), 0.5)$p.value else NA)
    }
  }
  list(gene = bind_rows(gene_tabs), conc = bind_rows(conc), da = da_all, peak_gr = peak_gr, label = label)
}

scope_summary <- function(gt, lines, scope) {
  lines <- intersect(lines, unique(gt$cell_line))
  if (length(lines) < 2) { cat("  scope", scope, ": fewer than 2 lines available, skipped\n"); return(NULL) }
  need_n <- ceiling(line_frac * length(lines))
  gt[gt$cell_line %in% lines, ] %>% group_by(mode, gene) %>%
    summarise(n_lines_tested = n(), n_rna_sig = sum(rna_sig), n_atac_sig = sum(atac_sig), n_concordant = sum(concordant),
              n_conc_high = sum(concordant & rna_log2fc > 0), n_conc_low = sum(concordant & rna_log2fc < 0),
              mean_rna_log2fc = mean(rna_log2fc), mean_atac_delta = mean(atac_delta), is_marker = any(is_marker), .groups = "drop") %>%
    mutate(scope = scope, lines_in_scope = length(lines), lines_needed = need_n,
           side = ifelse(n_conc_high >= n_conc_low, "high_side", "low_side"),
           n_agree = pmax(n_conc_high, n_conc_low),
           candidate = n_agree >= need_n & !is_marker) %>%
    arrange(desc(n_agree), desc(abs(mean_rna_log2fc))) %>% as.data.frame()
}

## ---- motif enrichment (no TF chosen in advance) --------------------------------------------------------
motif_pkgs <- c("motifmatchr", "TFBSTools", "JASPAR2022", "BSgenome.Hsapiens.UCSC.hg38", "Biostrings")
run_motifs <- function(des) {
  if (!do_motifs) return(NULL)
  if (!all(sapply(motif_pkgs, requireNamespace, quietly = TRUE))) {
    cat("\nMotif enrichment skipped; missing:", paste(motif_pkgs[!sapply(motif_pkgs, requireNamespace, quietly = TRUE)], collapse = ", "), "\n")
    return(NULL)
  }
  cat("\n[", des$label, "] motif enrichment: matching JASPAR2022 vertebrate motifs to tested peaks (a few minutes)\n")
  tested <- unique(unlist(lapply(des$da, function(d) d$peak)))
  gr <- des$peak_gr[des$peak_gr$peak %in% tested]
  genome <- BSgenome.Hsapiens.UCSC.hg38::BSgenome.Hsapiens.UCSC.hg38
  pwms <- TFBSTools::getMatrixSet(JASPAR2022::JASPAR2022, list(collection = "CORE", tax_group = "vertebrates", all_versions = FALSE))
  mm <- motifmatchr::matchMotifs(pwms, gr, genome = genome)
  M <- motifmatchr::motifMatches(mm); rownames(M) <- gr$peak
  colnames(M) <- paste0(sapply(pwms, TFBSTools::name), "|", names(pwms))
  gc <- as.numeric(Biostrings::letterFrequency(Biostrings::getSeq(genome, gr), "GC", as.prob = TRUE)); names(gc) <- gr$peak
  out <- list()
  for (ln in names(des$da)) {
    d <- des$da[[ln]]; d <- d[d$peak %in% rownames(M), ]
    for (side in c("high_side", "low_side")) {
      sgn <- if (side == "high_side") 1 else -1
      sig <- d$peak[d$padj < fdr_cut & sgn * d$delta >= da_delta_cut]
      if (length(sig) < min_motif_peaks) { cat(sprintf("  %-7s %-9s %d DA peaks (< %d), skipped\n", ln, side, length(sig), min_motif_peaks)); next }
      pool <- d$peak[d$padj >= fdr_cut]
      bins <- cut(gc, quantile(gc, 0:10 / 10), include.lowest = TRUE)
      names(bins) <- names(gc)
      bg <- unlist(lapply(levels(bins), function(b) {
        ns <- sum(bins[sig] == b, na.rm = TRUE); pb <- pool[bins[pool] == b & !is.na(bins[pool])]
        if (ns == 0 || length(pb) == 0) character(0) else sample(pb, min(length(pb), ns * bg_mult))
      }))
      a <- Matrix::colSums(M[sig, , drop = FALSE]); cc <- Matrix::colSums(M[bg, , drop = FALSE])
      b <- length(sig) - a; dd <- length(bg) - cc
      pv <- mapply(function(a1, b1, c1, d1) fisher.test(matrix(c(a1, b1, c1, d1), 2))$p.value, a, b, cc, dd)
      out[[paste(ln, side)]] <- data.frame(design = des$label, cell_line = ln, side = side, motif = colnames(M),
        n_da_peaks = length(sig), frac_da_with_motif = a / length(sig), frac_bg_with_motif = cc / length(bg),
        log2OR = log2(((a + 0.5) / (b + 0.5)) / ((cc + 0.5) / (dd + 0.5))), p = pv, padj = p.adjust(pv, "BH"))
    }
  }
  pl <- bind_rows(out)
  if (nrow(pl) == 0) return(NULL)
  summ <- pl %>% group_by(design, side, motif) %>%
    summarise(n_lines = n(), n_lines_sig = sum(padj < fdr_cut & log2OR > 0), mean_log2OR = mean(log2OR), .groups = "drop") %>%
    arrange(side, desc(n_lines_sig), desc(mean_log2OR)) %>% as.data.frame()
  list(perline = pl, summary = summ)
}


## ---- design 1: fusion-high vs fusion-low (groups from cell_groups.csv; each line tested on its own) --------------------------------
results <- list()
if (run_da) {
  results$fusion <- run_design("fusion", atac_counts, rna_data, meta$cell_line, grp_fusion, depth_all)
}
rm(atac_counts, rna_data); gc()

## ---- design 2: shNS vs shFLI1 (knockdown object; shNS plays the fusion-high role) ----------------------------------------------------
if (run_da_knockdown) {
  kd <- readRDS(file.path(data_dir, knockdown_file))
  cat("\n", knockdown_file, " assays: ", paste(Assays(kd), collapse = ", "), "\n", sep = "")
  atac_k <- NULL
  for (a in Assays(kd)) if (mean(grepl("^chr", head(rownames(kd[[a]]), 200))) > 0.9) atac_k <- a
  gex_k <- if (gex %in% Assays(kd)) gex else if ("RNA" %in% Assays(kd)) "RNA" else NULL
  if (is.null(atac_k) || is.null(gex_k)) stop("Could not identify ATAC / RNA assays in the knockdown object: ", paste(Assays(kd), collapse = ", "), call. = FALSE)
  cat("Using ATAC assay '", atac_k, "' and RNA assay '", gex_k, "'\n", sep = "")
  km <- kd@meta.data; km$cell <- rownames(km)
  km$side <- ifelse(km[[kd_cond_col]] == kd_ctrl, "high", ifelse(km[[kd_cond_col]] == kd_trt, "low", NA))
  km$cell_line <- sub(kd_line_strip, "", as.character(km[[kd_line_col]]))
  km <- km[!is.na(km$side), ]
  cat("Cells per line and condition:\n"); print(table(km$cell_line, km$side))
  grp_kd <- lapply(split(km, km$cell_line), function(x) list(high = x$cell[x$side == "high"], low = x$cell[x$side == "low"]))
  DefaultAssay(kd) <- gex_k; kd <- NormalizeData(kd)
  atac_counts <- get_counts(kd, atac_k); depth_k <- setNames(Matrix::colSums(atac_counts), colnames(atac_counts))
  rna_k <- GetAssayData(kd, assay = gex_k, layer = "data")
  rm(kd); gc()
  results$knockdown <- run_design("knockdown", atac_counts, rna_k, km$cell_line, grp_kd, depth_k)
  rm(atac_counts, rna_k); gc()
}

## ---- summaries, per design -----------------------------------------------------------------------------
kd_lines <- if (!is.null(results$knockdown)) unique(results$knockdown$gene$cell_line) else character(0)
top_print <- list()
for (des in results) {
  lab <- des$label
  write.csv(des$conc, file.path(output_dir, paste0("da_", lab, "_concordance_by_line.csv")), row.names = FALSE)
  cat("\n[", lab, "] RNA vs accessibility agreement per line (markers excluded)\n", sep = "")
  print(des$conc %>% mutate(across(where(is.numeric), ~ round(.x, 3))), row.names = FALSE)
  keep_cols <- des$gene$rna_sig | des$gene$atac_sig
  write.csv(des$gene[keep_cols, ], file.path(output_dir, paste0("da_", lab, "_gene_by_line.csv")), row.names = FALSE)
  da_scopes <- c(list(AllLines = unique(des$gene$cell_line)), group_lines)
  if (lab == "fusion" && length(kd_lines) > 0) da_scopes$KnockdownLines <- kd_lines
  sums <- bind_rows(lapply(names(da_scopes), function(s) scope_summary(des$gene, da_scopes[[s]], s)))
  write.csv(sums, file.path(output_dir, paste0("da_", lab, "_gene_consensus.csv")), row.names = FALSE)
  top_print[[lab]] <- sums
  for (s in unique(sums$scope)) {
    cat("\n[", lab, "] scope ", s, ": candidates (RNA and promoter/proximal accessibility both significant, same sign, in >= ",
        unique(sums$lines_needed[sums$scope == s]), " of ", unique(sums$lines_in_scope[sums$scope == s]), " lines)\n", sep = "")
    x <- sums[sums$scope == s & sums$candidate, ]
    x <- x[!duplicated(x$gene), ]
    print(head(x[, c("gene", "mode", "side", "n_agree", "lines_in_scope", "mean_rna_log2fc", "mean_atac_delta")], 15), row.names = FALSE)
  }
  mo <- run_motifs(des)
  if (!is.null(mo)) {
    write.csv(mo$perline, file.path(output_dir, paste0("da_", lab, "_motif_enrichment_by_line.csv")), row.names = FALSE)
    write.csv(mo$summary, file.path(output_dir, paste0("da_", lab, "_motif_enrichment_summary.csv")), row.names = FALSE)
    cat("\n[", lab, "] motifs enriched in peaks more open on each side (top 10 per side, by lines significant)\n", sep = "")
    print(mo$summary %>% group_by(side) %>% slice_head(n = 10) %>% mutate(mean_log2OR = round(mean_log2OR, 2)) %>% as.data.frame(), row.names = FALSE)
  }
}

## ---- do the two designs agree? -------------------------------------------------------------------------
if (!is.null(results$fusion) && !is.null(results$knockdown)) {
  a <- top_print$fusion %>% filter(scope == "KnockdownLines") %>%
    select(gene, mode, f_n_agree = n_agree, f_side = side, f_rna = mean_rna_log2fc, f_atac = mean_atac_delta, f_lines = lines_in_scope)
  b <- top_print$knockdown %>% filter(scope == "AllLines") %>%
    select(gene, mode, k_n_agree = n_agree, k_side = side, k_rna = mean_rna_log2fc, k_atac = mean_atac_delta, k_lines = lines_in_scope)
  both <- merge(a, b, by = c("gene", "mode"))
  both$same_side <- both$f_side == both$k_side
  both$both_have_support <- both$f_n_agree >= 1 & both$k_n_agree >= 1
  both <- both[order(-(both$f_n_agree + both$k_n_agree)), ]
  write.csv(both, file.path(output_dir, "da_fusion_vs_knockdown_agreement.csv"), row.names = FALSE)
  supp <- both[both$both_have_support, ]
  cat("\nGenes with RNA+accessibility support in the fusion groups (knockdown lines only) AND in the knockdown:", nrow(supp),
      "- same side in", sum(supp$same_side), "\n")
  print(head(supp[supp$same_side, c("gene", "mode", "f_n_agree", "k_n_agree", "f_side", "f_rna", "k_rna")], 20), row.names = FALSE)
}
cat("\nDone. Files written to", output_dir, "(prefix da_). 'high_side' = more in fusion-high / shNS; 'low_side' = more in fusion-low / shFLI1.\n")
}  # end section 4

