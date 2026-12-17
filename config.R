# config.R
# Shared definitions for the Ewing sarcoma project. Every numbered script starts with source("config.R"), so a definition lives
# in exactly one place (the score genes, the 20% cutoff, the genotype groups). Change it here and rerun; do not copy it into a script.
# Run the scripts with the working directory set to the folder that holds config.R.

## ---- paths -----------------------------------------------------------------------------------------------------------------
data_dir   <- ""           # the .rds objects live here
output_dir <- ""    # everything the scripts write goes here
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
all_parents_file <- "all_parents_seurat.rds"             # 9 Ewing sarcoma lines + 5 control lines
knockdown_file   <- "knockdown_seurat.rds"               # shNS vs shFLI1, 4 lines

## ---- assays ----------------------------------------------------------------------------------------------------------------
gex <- "GeneExpressionMatrix"; mot <- "MotifMatrix"; atac <- "ATAC"

## ---- the fusion score ------------------------------------------------------------------------------------------------------
# These 8 genes DEFINE fusion-high / fusion-low. score = module score of the activated genes - module score of the repressed genes.
# Because they define the groups, they are excluded from every DE list, enrichment and clustering (markers8).
act_v2   <- c("NR0B1", "STEAP1", "PRKCB", "CCND1", "FCGRT", "CITED2")   # activated by the fusion
rev_v2   <- c("CHST11", "TGFBR2")                                         # repressed by the fusion
markers8 <- c(act_v2, rev_v2)

## ---- cell lines ------------------------------------------------------------------------------------------------------------
ews_lines <- c("A4573", "A673", "CHLA9", "CHLA10", "PDX305", "RDES", "SKNMC", "TC32", "TC71")

## ---- cell-cycle stratification (phase-matched groups) --------------------------------------------------------------------------
# Within each cell line AND cell-cycle phase (G1 / S / G2M), cells are ranked on the fusion score; the top 20% are fusion-high and
# the bottom 20% fusion-low. G1/S/G2M composition is therefore the same in the two groups by design, so cell cycle cannot drive
# the difference. Line x phase strata with fewer than min_stratum cells are not used.
frac         <- 0.20
min_stratum  <- 10
min_cells_line <- 30     # a line needs at least this many high and low cells to get its own DE

## ---- DE and significance cut-offs --------------------------------------------------------------------------------------------
de_min_pct <- 0.10       # gene must be detected in >= 10% of cells of either group
fc_cut     <- 0.25       # |log2FC| cut-off for "significant" gene lists (ChEA3 lists use >= on the value rounded to 3 decimals)
padj_cut   <- 0.05
line_frac  <- 0.60       # consensus rules: a gene / pathway needs support in >= ceiling(line_frac x lines in the scope) lines
# p-values treat cells as independent, so they are optimistic. The line is the unit of replication: lean on effect size and on
# how many lines agree (lines_same_sign, n_lines_sig) rather than on the p-values.

## ---- genotype groups (each group is its own independent test; groups are never compared with each other) ----------------------------
# A4573 and PDX305 are not in DepMap.
#   TP53   mutant: A673, CHLA10, RDES, SKNMC, TC71 (DepMap). CHLA9 and TC32: no call.
#   CDKN2A loss  : A673, CHLA9, RDES, TC32, TC71 (copy-number deep loss). CHLA10 and SKNMC: intact.
#   STAG2 altered: TC32 = DepMap frameshift (p.Y636LfsTer6, likely loss of function).
#                  A4573 = literature call (Solomon 2011, per the project notes)
#                  CHLA9 = two in-frame insertions (DepMap, not flagged loss of function) and is left out of the altered group; the
#                  oncoplot draws it. This is why the oncoplot and this group differ.
group_lines <- list(
  TP53_mutant   = c("A673", "CHLA10", "RDES", "SKNMC", "TC71"),
  TP53_no_call  = c("CHLA9", "TC32"),
  CDKN2A_loss   = c("A673", "CHLA9", "RDES", "TC32", "TC71"),
  CDKN2A_intact = c("CHLA10", "SKNMC"),
  STAG2_altered = c("A4573", "TC32"))
scopes <- c(list(AllLines = ews_lines), group_lines)      # every DE / enrichment scope, each an independent test

## ---- knockdown object ----------------------------------------------------------------------------------------------------------
kd_cond_col <- "cond"; kd_ctrl <- "shNS"; kd_trt <- "shFLI"     # shNS = fusion intact (the "high" side); shFLI = FLI1 knocked down
kd_sample_col <- "Sample"
kd_line_col   <- "cell_line"     # used for per-line knockdown DE if the column exists
kd_line_strip <- "_sh.*$"        # in this object cell_line holds line + condition ("A673_shNS", "A673_shFLI1"); this suffix is removed to get the line
kd_logfc_threshold <- 0.25       # same as the earlier knockdown DE, so numbers stay comparable

## ---- key downstream genes for the oncoplots ---------------------------------------------------------------------------------------
key_genes_user <- c("TEAD1", "VRK1", "GPX4", "TXNRD1", "SEPSECS", "EEFSEC", "PSTK", "SEPHS2", "IGF1R", "STAG1", "TRPM4", "ATP1A1", "HMGB1", "PRMT1", "PKP1", "POU3F1", "DCDC2", "BCL11B", "COL13A1", "STEAP2", "MMP2", "DCLK2", "CDKL1", "COL1A2", "FRMD6", "RAI14", "PLSCR4", "COL5A1", "TPM1", "TEAD2", "TEAD3", "TEAD4")                                 # shown on the oncoplot whatever the data say (target-priority and selenoprotein genes); genes not in the data are reported. Edit freely.
                                 # Changing this list needs a rerun of 01 (section 8 writes keygenes_by_line.csv), then 03.
picked_need_sig  <- TRUE         # picked / top-30 genes must also be significant (padj_cut) in some lines (picked_min_sig_lines)
picked_min_sig_lines <- 3        # ... significant (adj p < padj_cut) in at least this many lines (the 7-line same-sign rule still applies)
picked_drop_ribo <- TRUE         # drop ribosomal genes from the picked / top-30 lists (they rank high on effect size alone)
ribo_pat         <- "^(RPL|RPS|MRPL|MRPS)[0-9]|^RPLP[0-9]|^RPSA$|^RPL[0-9]+L$"
line_norm      <- "q"            # "q" = divide each line's log2FC by its own effect size (stops CHLA10 dominating); "none" = raw log2FC
line_norm_q    <- 0.95           # quantile of |log2FC| (expressed coding genes) used as the line's effect size
n_dir_each     <- 30             # genes per direction in the two gene-set oncoplots (higher in fusion-high / higher in fusion-low)
n_auto_each    <- 6              # plus this many picked by rule in each direction (no names chosen by hand)
auto_min_lines <- 7              # rule: same sign of high-vs-low log2FC in at least this many lines,
auto_min_pct   <- 0.20           #       expressed in >= this fraction of cells on average, ranked by mean |log2FC|

## ---- follow-up genes for the target-prioritization step (04) ------------------------------------------------------------------------
# These are reported in full in 04_target_prioritization.R whatever the rules say (like key_genes_user, they never change the ranking of the
# other genes). Genes not in the data are listed as such. Edit freely.
watch_genes <- c("TEAD1", "TEAD2", "TEAD3", "TEAD4", "YAP1", "WWTR1", "GLI3", "ATAD2", "VRK1",
                 "GPX4", "TXNRD1", "SEPSECS", "EEFSEC", "PSTK", "SEPHS2", "STAG1", "STAG2", "NIPBL", "VRK2")

## ---- non-coding filter (applied to gene lists that go to ChEA3 / pathway work) ----------------------------------------------------
noncoding_pat <- "^(AC[0-9]|AL[0-9]|AP[0-9]|LINC|MIR[0-9]|SNOR|LOC[0-9]|RP[0-9]+-|CT[ABCD]-)|-AS[0-9]|-IT[0-9]|^(DNM3OS|CYTOR|PCAT[0-9]+|MEG3|H19|MALAT1|NEAT1|Z99289\\.[0-9])$"
is_noncoding <- function(x) grepl(noncoding_pat, x)

## ---- helpers ---------------------------------------------------------------------------------------------------------------------
# Phase-matched groups: ranks within line x phase. m needs columns cell, cell_line, Phase and the score column. Returns "high"/"low"/"mid" by cell.
assign_phase_matched <- function(m, score_col, frac, min_n) {
  key <- paste(m$cell_line, m$Phase, sep = "|")
  n <- ave(seq_along(key), key, FUN = length)
  r <- ave(m[[score_col]], key, FUN = function(x) rank(x, ties.method = "first") / length(x))
  setNames(ifelse(n < min_n, "mid", ifelse(r > 1 - frac, "high", ifelse(r <= frac, "low", "mid"))), m$cell)
}
# Plain within-line quintiles, NOT matched for phase (kept only as an optional sensitivity check).
assign_line_quintile <- function(m, score_col, frac) {
  r <- ave(m[[score_col]], m$cell_line, FUN = function(x) rank(x, ties.method = "first") / length(x))
  setNames(ifelse(r > 1 - frac, "high", ifelse(r <= frac, "low", "mid")), m$cell)
}
# mean of expm1() per row of a log-normalised matrix: the right "average expression" for a log2 fold change
mean_expm1 <- function(M) { M <- as(M, "CsparseMatrix"); M@x <- expm1(M@x); Matrix::rowMeans(M) }
zs <- function(x) { s <- sd(x, na.rm = TRUE); if (is.na(s) || s == 0) rep(0, length(x)) else (x - mean(x, na.rm = TRUE)) / s }
find_file <- function(f, required = TRUE) { p <- file.path(c(output_dir, data_dir), f); p <- p[file.exists(p)]
  if (!length(p)) { if (required) stop("Could not find ", f, " in output_dir or data_dir.", call. = FALSE) else return(NA_character_) }; p[1] }
