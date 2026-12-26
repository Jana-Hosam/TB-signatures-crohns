# =============================================================
# Step 02: Load and clean the TB dataset (GSE42834)
# =============================================================
library(GEOquery)
library(SummarizedExperiment)
setwd("A:/advancedproject")
source("functions.R")
dir.create("data", showWarnings = FALSE)

# ---- 1. Load data (downloaded manually from GEO) ----
tb <- getGEO(filename = "data/GSE42834_series_matrix.txt.gz", destdir = "data")
dim(tb)
tb_symbols <- rowData(tb)$Symbol

# ---- 2. Match signature genes to array gene names ----
focus_sigs <- readRDS("data/focus_sigs.rds")

# Legacy symbols on the array (checked one by one; see notes)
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
# LINC00402 not on the array (searched symbol, previous symbol,
# LOC ID, Entrez ID, RefSeq ID -> no probes)

focus_sigs_tb <- lapply(focus_sigs, rename_genes, alias_map = alias_map)
setdiff(unique(unlist(focus_sigs_tb)), tb_symbols)   # expect "LINC00402" only
saveRDS(focus_sigs_tb, "data/focus_sigs_tb.rds")

# ---- 3. Clean sample groups ----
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
# Not mapped on purpose -> NA -> removed:
#   "pneumonia" (lowercase): pre/post antibiotic, same patients
#   NA: sarcoidosis follow-up samples (repeated patients)
colData(tb)$group <- unname(group_map[colData(tb)$disease.state.ch1])
table(colData(tb)$group, useNA = "ifany")

tb_clean <- tb[, !is.na(colData(tb)$group)]

# ---- 4. Keep whole blood only (remove sorted cell subsets) ----
wb <- tolower(colData(tb_clean)$source_name_ch1) == "whole blood"
tb_clean <- tb_clean[, wb]
dim(tb_clean)                         # expect 47323 x 254
table(colData(tb_clean)$group)

# ---- 5. Save ----
saveRDS(tb_clean, "data/tb_clean.rds")
