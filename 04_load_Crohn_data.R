# =============================================================
# 04_load_Crohn_data.R
# Purpose: load paediatric Crohn's disease data (GSE112057, RNA-seq),
#          fix gene names and convert counts to log2 CPM
# Input:   data/GSE112057_RawCounts_dataset.txt.gz,
#          data/GSE112057_series_matrix.txt.gz,
#          data/focus_sigs.rds, data/sig_dirs.rds
# Output:  data/cd_clean.rds, data/alias_map_cd.rds
# =============================================================

library(GEOquery)
library(SummarizedExperiment)
source("functions.R")

# 1. Load raw counts
counts_raw <- read.delim("data/GSE112057_RawCounts_dataset.txt.gz", check.names = FALSE)

# 2. Handle duplicated gene names
# Some names were turned into dates by Excel (e.g. MARCH1 -> "1-Mar").
# Duplicated date-like names are ambiguous, so they are removed;
# other duplicates are summed.
dup_genes <- unique(counts_raw$Gene[duplicated(counts_raw$Gene)])
ambiguous <- counts_raw$Gene %in% dup_genes & grepl("-Mar|-Sep|-Dec", counts_raw$Gene)
stopifnot(sum(ambiguous) == 4)

keep_rows <- !ambiguous
counts <- rowsum(as.matrix(counts_raw[keep_rows, -1]), group = counts_raw$Gene[keep_rows])
stopifnot(!any(duplicated(rownames(counts))))

# 3. Map signature genes to the names used in this table
# (found by searching the table for each missing gene)
alias_map_cd <- c(
  SEPT1    = "1-Sep",
  C20orf24 = "C20orf24TGIF2C20orf24TGIF2",
  MCL1     = "MCL1ADAMTSL4AS1",
  NPC2     = "MIR4709NPC2",
  USP15    = "USP15MIR6125",
  DEFA3    = "DEFA1BDEFA1DEFA3"
)
# Not usable: SCO2 (merged with TYMP, a different protein-coding gene),
# HLA-F, LOC728744, LINC00402 (not in the count table)
saveRDS(alias_map_cd, "data/alias_map_cd.rds")

focus_sigs <- readRDS("data/focus_sigs.rds")
sig_dirs   <- readRDS("data/sig_dirs.rds")
all_needed <- unique(c(unlist(focus_sigs), unlist(sig_dirs)))
print(setdiff(rename_genes(all_needed, alias_map_cd), rownames(counts)))  # still missing

# 4. Sample groups from the series matrix
cd_info <- colData(getGEO(filename = "data/GSE112057_series_matrix.txt.gz", getGPL = FALSE))
cd_info$sample_id <- sub("_.*", "", cd_info$title)
stopifnot(all(colnames(counts) %in% cd_info$sample_id))

group_map_cd <- c(
  "Control"            = "Healthy",
  "Crohn's Disease"    = "Crohns",
  "Ulcerative Colitis" = "UC",
  "Oligoarticular JIA" = "JIA_oligo",
  "Polyarticular JIA"  = "JIA_poly",
  "Systemic JIA"       = "JIA_systemic"
)
idx      <- match(colnames(counts), cd_info$sample_id)
group_cd <- unname(group_map_cd[cd_info$disease.state..diagnosis..ch1[idx]])
print(table(group_cd, useNA = "ifany"))

# 5. Normalise: log2 counts per million
cd_expr <- log2_cpm(counts)

# 6. Save as a SummarizedExperiment
cd_col <- cd_info[idx, ]
rownames(cd_col) <- colnames(cd_expr)
cd_col$group <- group_cd

cd_clean <- SummarizedExperiment(assays = list(log2cpm = cd_expr), colData = cd_col)
saveRDS(cd_clean, "data/cd_clean.rds")