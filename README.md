# Single-cell Multiome Analysis of Fusion States in Ewing Sarcoma

R scripts for the practicum report *Single-cell Multiome Analysis of Fusion States in Ewing Sarcoma*. The analysis scores single cells from nine Ewing sarcoma cell lines for EWSR1::FLI1 activity, compares fusion-high and fusion-low cells, checks the result against an FLI1 knockdown and patient tumors, and ranks candidate genes.

## Data (not included)
- Waltner et al. multiome Seurat objects: `all_parents_seurat.rds` and `knockdown_seurat.rds`
- Single-nucleus tumor data from the Single-Cell Pediatric Cancer Atlas, project SCPCP000015
- DepMap mutation and copy-number calls, ChEA3 result tables, and the IUPHAR/BPS Guide to Pharmacology targets file

## Setup
1. Install R (4.3.3 was used) and associated packages: Seurat, dplyr, tidyr, presto, fgsea, msigdbr, edgeR, limma, ComplexHeatmap and circlize.
2. Edit pathways for `data_dir` and `output_dir` at the top of `config.R` to point to data and output folders.
3. Run scripts from the directory that contains `config.R`.

## Run order
1. `01_rna_de_enrichment.R` – fusion score, genotype groups, differential expression analysis, pathway enrichment analysis
2. `02_atac_analysis.R` – chromatin accessibility and motif activity
3. `04_target_prioritization.R` – candidate ranking
4. `05_primary_tumors.R` – patient tumor replication
5. `06_tumor_selectivity_tead.R` – tumor selectivity and TEAD target score
6. `03_figures.R` and `03b_umap.R` – Figure generation

`config.R` contains all of the shared settings.
