# =============================================================
# 02_load_TB_data.R
# Purpose: load and clean the TB reference dataset (GSE42834)
# Input:   data/GSE42834_series_matrix.txt.gz, data/focus_sigs.rds
# Output:  data/tb_clean.rds, data/alias_map_tb.rds, data/focus_sigs_tb.rds
# =============================================================

library(GEOquery)
library(SummarizedExperiment)
source("functions.R")
dir.create("data", showWarnings = FALSE)

# 1. Load data (series matrix downloaded manually from GEO)
tb <- getGEO(filename = "data/GSE42834_series_matrix.txt.gz", destdir = "data")
tb_symbols <- rowData(tb)$Symbol

# 2. Match signature genes to the gene names on the array
focus_sigs <- readRDS("data/focus_sigs.rds")

# Legacy symbols used on the array (checked one by one)
alias_map <- c(
  SRSF5     = "SFRS5",
  FAM198B   = "C4orf18",
  LPAR6     = "P2RY5",
  ACOT13    = "THEM2",
  EPG5      = "KIAA1632",
  SMIM14    = "C4orf34",
  FAM225A   = "C9orf109",
  LRRC37A4P = "LRRC37A4",
  SEPT1     = "Septin 1"
)
saveRDS(alias_map, "data/alias_map_tb.rds")

# LINC00402 has no probe on this array (searched by symbol, previous
# symbol, LOC ID, Entrez ID and RefSeq ID)
focus_sigs_tb <- lapply(focus_sigs, rename_genes, alias_map = alias_map)
missing_genes <- setdiff(unique(unlist(focus_sigs_tb)), tb_symbols)
stopifnot(identical(missing_genes, "LINC00402"))
saveRDS(focus_sigs_tb, "data/focus_sigs_tb.rds")

# 3. Clean sample groups
group_map <- c(
  "TB"                     = "TB",
  "Control"                = "Healthy",
  "Active Sarcoid"         = "Sarcoidosis",
  "Active sarcoidosis"     = "Sarcoidosis",
  "Sarcoid"                = "Sarcoidosis",
  "Non-active sarcoidosis" = "Sarcoidosis_inactive",
  "lung cancer"            = "Lung_cancer",
  "Pneumonia"              = "Pneumonia",
  "Baseline"               = "Pneumonia"     # pneumonia training-set samples
)
# Left unmapped on purpose (become NA and are removed):
#   "pneumonia" (lowercase): pre/post antibiotic samples of the same patients
#   NA: sarcoidosis follow-up samples (repeated patients)
colData(tb)$group <- unname(group_map[colData(tb)$disease.state.ch1])
tb_clean <- tb[, !is.na(colData(tb)$group)]

# 4. Keep whole blood only (remove sorted cell subsets)
wb <- tolower(colData(tb_clean)$source_name_ch1) == "whole blood"
tb_clean <- tb_clean[, wb]
stopifnot(ncol(tb_clean) == 254)
print(table(colData(tb_clean)$group))

# 5. Save
saveRDS(tb_clean, "data/tb_clean.rds")