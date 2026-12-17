# 04_target_prioritization.R
# From the gene lists to a ranked list of candidate targets. Every gene that is significant in any scope (all lines, each genotype group)
# is scored on the same rules; no gene is picked by hand. watch_genes (config.R) are reported in full whatever the rules say.
#
#   1. Candidate genes from group_significant_genes.csv (coding, score genes excluded) with direction, line support, knockdown agreement
#   2. Accessibility support: the knockdown differential-accessibility consensus (da_knockdown_gene_consensus.csv) must agree in direction
#   3. Transcription-factor support: ChEA3 rank (in the matching list) plus the factor's own motif moving the same way (motif_fusion_summary_all.csv)
#   4. Druggability: IUPHAR / Guide to Pharmacology target classes, optional extra list; phase-separation flag (PhaSepDB)
#   5. PubMed records that mention the gene together with Ewing sarcoma (optional, needs internet from R): information only, not used for ranking
#   6. Outputs target_candidates_all.csv, target_candidates_ranked.csv, watch_genes_report.csv. 
#

source("config.R")
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(data.table) })
set.seed(42)

run_pubmed  <- TRUE        # needs internet from R; ~0.4 s per gene (set ncbi_api_key to go faster)
ncbi_api_key <- ""         # optional
iuphar_file <- "targets_and_families.csv"
phasepdb_file <- "PhaSepDB_transcriptional_condensate_genes.csv"
extra_druggable_file <- "extra_druggable_genes.csv"     # optional: csv with columns gene, source (anything you curate by hand)
chea3_files <- c(higher = "Integrated_meanRank_allLinesHigher.tsv", lower = "Integrated_meanRank_allLinesLower.tsv")
top_n_chea3 <- 100; min_libs <- 3; need_chip <- TRUE
n_pubmed_max <- 200        # PubMed lookups for the best-supported genes (plus watch_genes)
out <- function(f) file.path(output_dir, f)
norm <- function(x) toupper(gsub("[^A-Za-z0-9]", "", x))

## =============================================================================================================================
## 1. Candidate genes and RNA / knockdown evidence
## =============================================================================================================================
gs <- read.csv(find_file("group_significant_genes.csv"), stringsAsFactors = FALSE)
all_genes_seen <- unique(gs$gene)
gs <- gs %>% filter(!noncoding, !(gene %in% markers8))
cat("Significant genes (coding, score genes excluded):", n_distinct(gs$gene), "across", n_distinct(gs$set), "scopes\n")

sc_all <- gs %>% filter(set == "AllLines") %>%
  transmute(gene, log2FC_all = log2FC, padj_all = p_adj, n_lines_all = n_lines, n_lines_sig_all = n_lines_sig,
            lines_same_sign_all = lines_same_sign, pct_high_all = pct_high, pct_low_all = pct_low)
cons <- gs %>% group_by(gene) %>%
  summarise(n_scopes_sig = n_distinct(set), scopes = paste(sort(unique(set)), collapse = ";"),
            mean_log2FC_sets = mean(log2FC), n_scopes_same = max(sum(log2FC > 0), sum(log2FC < 0)),
            kd_log2FC = dplyr::first(kd_log2FC[!is.na(kd_log2FC)]), kd_status = dplyr::first(kd_status[!is.na(kd_status)]), .groups = "drop")
cand <- cons %>% left_join(sc_all, by = "gene") %>%
  mutate(direction = ifelse(coalesce(log2FC_all, mean_log2FC_sets) > 0, "higher_with_fusion", "lower_with_fusion"),
         need_lines = ifelse(is.na(n_lines_all), NA, ceiling(line_frac * n_lines_all)),
         rna_consistent = (!is.na(lines_same_sign_all) & lines_same_sign_all >= need_lines & n_lines_sig_all >= 2) | n_scopes_same >= 2,
         kd_agrees = !is.na(kd_status) & kd_status == "agrees",
         effect = pmax(abs(coalesce(log2FC_all, mean_log2FC_sets)), abs(coalesce(kd_log2FC, 0))))

## =============================================================================================================================
## 2. Accessibility support (knockdown design: shNS vs shFLI1, each gene's promoter / proximal peaks vs its RNA)
## =============================================================================================================================
cand$atac_kd_lines <- NA_integer_; cand$atac_kd_of <- NA_integer_; cand$atac_kd_side <- NA_character_; cand$atac_fusion_lines <- NA_integer_
f_dk <- find_file("da_knockdown_gene_consensus.csv", required = FALSE)
if (!is.na(f_dk)) {
  dk <- fread(f_dk) %>% filter(scope == "AllLines", !is_marker) %>% group_by(gene) %>% slice_max(n_agree, n = 1, with_ties = FALSE) %>% ungroup()
  m <- match(cand$gene, dk$gene)
  cand$atac_kd_lines <- dk$n_agree[m]; cand$atac_kd_of <- dk$lines_in_scope[m]; cand$atac_kd_side <- dk$side[m]
} else cat("da_knockdown_gene_consensus.csv not found: accessibility support skipped.\n")
f_df <- find_file("da_fusion_gene_consensus.csv", required = FALSE)
if (!is.na(f_df)) {      # natural fusion-high/low variation: almost no differentially accessible peaks, so this is reported but not used in the rules
  df <- fread(f_df) %>% filter(scope == "AllLines", !is_marker) %>% group_by(gene) %>% summarise(n = max(n_agree), .groups = "drop")
  cand$atac_fusion_lines <- df$n[match(cand$gene, df$gene)]
}
cand <- cand %>% mutate(atac_support = !is.na(atac_kd_lines) & atac_kd_lines >= ceiling(line_frac * atac_kd_of) &
                          ((atac_kd_side == "high_side") == (direction == "higher_with_fusion")))

## =============================================================================================================================
## 3. Transcription-factor support: ChEA3 rank in the matching list + the factor's own motif moving the same way
## =============================================================================================================================
cand$chea3_rank <- NA_integer_; cand$motif <- NA_character_; cand$motif_mean_d <- NA_real_; cand$motif_lines_same <- NA_integer_
cand$motif_fdr <- NA_real_; cand$motif_n_lines <- NA_integer_
f_ms <- find_file("motif_fusion_summary_all.csv", required = FALSE)
chea3_paths <- vapply(chea3_files, function(f) find_file(f, required = FALSE), character(1))
if (!is.na(f_ms) && any(!is.na(chea3_paths))) {
  ms <- read.csv(f_ms, stringsAsFactors = FALSE)
  ch <- bind_rows(lapply(names(chea3_paths)[!is.na(chea3_paths)], function(nm) {
    x <- read.delim(chea3_paths[[nm]], check.names = FALSE, stringsAsFactors = FALSE)
    x$n_libs <- lengths(strsplit(x$Library, ";")); x$has_chip <- grepl("ChIP-seq", x$Library); x$list <- nm; x$Rank <- as.integer(x$Rank)
    x[, c("list", "Rank", "TF", "n_libs", "has_chip")] })) %>%
    filter(Rank <= top_n_chea3, n_libs >= min_libs, !need_chip | has_chip)
  has_token <- function(motif, tf) {
    m <- gregexpr(toupper(tf), toupper(motif), fixed = TRUE)[[1]]
    if (m[1] == -1) return(FALSE)
    L <- nchar(tf); n <- nchar(motif)
    any(vapply(m, function(s) { b <- if (s > 1) substr(motif, s - 1, s - 1) else ""; a <- if (s + L <= n) substr(motif, s + L, s + L) else ""
      !grepl("[A-Za-z0-9]", b) && !grepl("[A-Za-z0-9]", a) }, logical(1)))
  }
  for (i in seq_len(nrow(cand))) {
    want <- ifelse(cand$direction[i] == "higher_with_fusion", "higher", "lower")
    r <- ch$Rank[ch$TF == cand$gene[i] & ch$list == want]
    if (length(r)) cand$chea3_rank[i] <- min(r)
    hit <- ms$motif[vapply(ms$motif, has_token, logical(1), tf = cand$gene[i])]
    if (length(hit)) {
      s <- ms[ms$motif %in% hit, ]; s <- s[which.max(abs(s$mean_d)), ]
      cand$motif[i] <- s$motif; cand$motif_mean_d[i] <- s$mean_d; cand$motif_fdr[i] <- s$fdr; cand$motif_n_lines[i] <- s$n_lines
      cand$motif_lines_same[i] <- if (cand$direction[i] == "higher_with_fusion") s$n_lines_pos else s$n_lines_neg
    }
  }
} else cat("ChEA3 tables or motif_fusion_summary_all.csv not found: factor support skipped.\n")
cand <- cand %>% mutate(tf_support = !is.na(chea3_rank) & !is.na(motif_mean_d) & motif_fdr < 0.05 &
                          sign(motif_mean_d) == ifelse(direction == "higher_with_fusion", 1, -1) &
                          motif_lines_same >= ceiling(line_frac * motif_n_lines))
cand$evidence_points <- cand$rna_consistent + cand$kd_agrees + (cand$atac_support | cand$tf_support)

watch_all <- unique(watch_genes)

## =============================================================================================================================
## 4. Druggability: IUPHAR, optional extra list, phase-separation flag
## =============================================================================================================================
iu <- NULL; ex <- NULL
cand$iuphar_type <- NA_character_; cand$iuphar_family <- NA_character_; cand$iuphar_target <- NA_character_; cand$extra_druggable <- FALSE
f_iu <- file.path(data_dir, iuphar_file)
if (file.exists(f_iu)) {
  iu <- read.csv(f_iu, skip = 1, check.names = FALSE, stringsAsFactors = FALSE)
  iu <- iu[!is.na(iu[["HGNC symbol"]]) & nzchar(iu[["HGNC symbol"]]), ] %>% distinct(`HGNC symbol`, .keep_all = TRUE)
  mi <- match(cand$gene, iu[["HGNC symbol"]])
  cand$iuphar_type <- iu[["Type"]][mi]; cand$iuphar_family <- iu[["Family name"]][mi]; cand$iuphar_target <- iu[["Target name"]][mi]
} else cat("IUPHAR file not found at", f_iu, "- download targets_and_families.csv from guidetopharmacology.org/download.jsp.\n")
f_ex <- find_file(extra_druggable_file, required = FALSE)
if (!is.na(f_ex)) { ex <- read.csv(f_ex, stringsAsFactors = FALSE); cand$extra_druggable <- cand$gene %in% ex$gene }
f_ps <- find_file(phasepdb_file, required = FALSE)
cand$phase_separation <- if (!is.na(f_ps)) cand$gene %in% read.csv(f_ps)$gene_symbol else NA
cand$druggable <- !is.na(cand$iuphar_type) | cand$extra_druggable

## =============================================================================================================================
## 5. Novelty: PubMed records mentioning the gene and Ewing sarcoma
## =============================================================================================================================
cand$pubmed_ewing <- NA_integer_
pubmed_count <- function(g) {
  q <- paste0(g, "[Title/Abstract] AND (\"Ewing sarcoma\"[Title/Abstract] OR \"Ewing's sarcoma\"[Title/Abstract] OR \"Ewing family\"[Title/Abstract])")
  u <- paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed&rettype=count&term=", utils::URLencode(q, reserved = TRUE),
              if (nzchar(ncbi_api_key)) paste0("&api_key=", ncbi_api_key) else "")
  r <- tryCatch(paste(readLines(url(u), warn = FALSE), collapse = ""), error = function(e) NA_character_)
  if (is.na(r)) return(NA_integer_)
  as.integer(sub(".*<Count>([0-9]+)</Count>.*", "\\1", r))
}
if (run_pubmed) {
  prelim <- cand %>% arrange(desc(evidence_points), desc(druggable), desc(effect)) %>% pull(gene)
  to_look <- unique(c(watch_all, head(prelim, n_pubmed_max)))
  cat("PubMed lookups:", length(to_look), "genes\n")
  pc <- setNames(rep(NA_integer_, length(to_look)), to_look)
  for (g in to_look) { pc[g] <- pubmed_count(g); Sys.sleep(if (nzchar(ncbi_api_key)) 0.12 else 0.4) }
  cand$pubmed_ewing <- unname(pc[cand$gene])
  if (all(is.na(pc))) cat("No PubMed answers (no internet from R?): PubMed counts left blank.\n")
}

## =============================================================================================================================
## 6. Ranking and outputs
## =============================================================================================================================
cand <- cand %>% mutate(state = ifelse(direction == "higher_with_fusion", "fusion-high state", "fusion-low state")) %>%
  arrange(desc(evidence_points), desc(druggable), desc(effect))
cand$rank <- seq_len(nrow(cand))
lead <- c("rank", "gene", "direction", "state", "evidence_points", "druggable", "pubmed_ewing")
write.csv(cand %>% select(all_of(lead), everything()), out("target_candidates_all.csv"), row.names = FALSE)
ranked <- cand %>% filter(evidence_points >= 2) %>% select(all_of(lead), log2FC_all, n_lines_sig_all, n_lines_all, lines_same_sign_all, n_scopes_sig, scopes,
  kd_log2FC, atac_kd_lines, atac_kd_of, atac_support, chea3_rank, motif, motif_mean_d, motif_lines_same, tf_support,
  iuphar_type, iuphar_family, iuphar_target, extra_druggable, phase_separation)
write.csv(ranked, out("target_candidates_ranked.csv"), row.names = FALSE)

# watch genes: reported in full, including genes that are not in the significant lists
w <- data.frame(gene = watch_all, stringsAsFactors = FALSE) %>%
  left_join(cand %>% select(-rank), by = "gene") %>%
  mutate(in_significant_lists = gene %in% cand$gene)
f_pl <- find_file("DE_per_line.csv", required = FALSE)
if (!is.na(f_pl)) {      # what the per-line DE says about each watch gene, significant or not (positive = higher in fusion-high)
  pl <- fread(f_pl)[gene %in% watch_all]
  pls <- pl %>% group_by(gene) %>% summarise(de_lines_tested = n(), de_mean_log2FC = round(mean(avg_log2FC), 3),
           de_lines_same_sign = max(sum(avg_log2FC > 0), sum(avg_log2FC < 0)), de_lines_sig = sum(p_val_adj < padj_cut & abs(avg_log2FC) > fc_cut), .groups = "drop")
  w <- left_join(w, pls, by = "gene")
}
write.csv(w, out("watch_genes_report.csv"), row.names = FALSE)

cat("\nEvidence points among all significant genes:\n"); print(table(cand$evidence_points, cand$state))
cat("\nGenes with 3 evidence points that are druggable:", sum(cand$evidence_points == 3 & cand$druggable), "of", sum(cand$evidence_points == 3), "\n")
show <- c("rank", "gene", "evidence_points", "druggable", "log2FC_all", "kd_log2FC", "atac_support", "tf_support", "iuphar_type", "pubmed_ewing")
for (st in c("fusion-high state", "fusion-low state")) {
  cat("\n=== Top candidates, ", st, " (evidence points, then druggable) ===\n", sep = "")
  print(as.data.frame(cand %>% filter(state == st, evidence_points >= 2) %>% head(25) %>% select(any_of(show)) %>%
                        mutate(across(where(is.numeric), ~ round(.x, 2)))), row.names = FALSE)
}
cat("\n=== watch genes ===\n")
print(as.data.frame(w %>% select(any_of(c("gene", "in_significant_lists", "direction", "evidence_points", "rna_consistent", "kd_agrees", "atac_support",
                                         "tf_support", "druggable", "pubmed_ewing", "de_mean_log2FC", "de_lines_same_sign"))) %>%
                      mutate(across(where(is.numeric), ~ round(.x, 2)))), row.names = FALSE)
cat("\nWatch genes that are not in any significant list are shown with in_significant_lists = FALSE; their per-line RNA result is in watch_genes_report.csv (de_mean_log2FC, de_lines_tested).\n")
cat("\nDone. Files in", output_dir, ": target_candidates_all.csv, target_candidates_ranked.csv, watch_genes_report.csv\n")
