# =============================================================
# 03_score_TB.R
# Purpose: collapse probes to genes, score signatures in GSE42834,
#          and validate the scoring on TB vs healthy
# Input:   data/tb_clean.rds, data/focus_sigs_tb.rds, data/alias_map_tb.rds
# Output:  data/tb_gene_expr.rds, data/sig_dirs.rds,
#          results/auc_table_TB_ssGSEA.csv, results/auc_table_TB_direction.csv
# =============================================================

library(SummarizedExperiment)
library(TBSignatureProfiler)
source("functions.R")
dir.create("results", showWarnings = FALSE)

tb_clean <- readRDS("data/tb_clean.rds")
group    <- colData(tb_clean)$group

# 1. Collapse probes to genes (mean of probes per gene)
expr    <- assay(tb_clean)
symbols <- rowData(tb_clean)$Symbol
keep    <- !is.na(symbols) & symbols != ""   # 3270 probes have no symbol

sums      <- rowsum(expr[keep, ], group = symbols[keep])
n_probes  <- as.vector(table(symbols[keep])[rownames(sums)])
gene_expr <- sums / n_probes
stopifnot(nrow(gene_expr) == 31426)
saveRDS(gene_expr, "data/tb_gene_expr.rds")

# 2. ssGSEA scores (direction-agnostic, for comparison)
focus_sigs_tb <- readRDS("data/focus_sigs_tb.rds")
scores <- runTBsigProfiler(
  input        = gene_expr,
  signatures   = focus_sigs_tb,
  algorithm    = "ssGSEA",
  outputFormat = "matrix",
  parallel.sz  = 1,
  update_genes = FALSE
)

auc_ssgsea <- data.frame(
  signature     = rownames(scores),
  TB_vs_Healthy = apply(scores, 1, function(s) auc_manual(s[group == "TB"], s[group == "Healthy"])),
  TB_vs_Sarcoid = apply(scores, 1, function(s) auc_manual(s[group == "TB"], s[group == "Sarcoidosis"]))
)
write.csv(auc_ssgsea, "results/auc_table_TB_ssGSEA.csv", row.names = FALSE)

# 3. Gene directions from the original papers (up = higher in TB)
sig_dirs <- list(
  Sweeney_OD_3    = list(up = c("GBP5", "DUSP3"),             down = "KLF2"),
  Maertzdorf_4    = list(up = c("GBP1", "IFITM3", "P2RY14"),   down = "ID3"),
  PennNich_RISK_6 = list(up = c("GBP2", "FCGR1B", "SERPING1"), down = c("TUBGCP6", "TRMT2A", "SDR39U1")),
  Kaforou_27      = list(                                      # Kaforou 2013, Table S1
    up   = c("GAS6", "ANKRD22", "LHFPL2", "FCGR1A", "C5", "C1QC", "FLVCR2", "VAMP5",
             "FAM198B", "FCGR1B", "FAM20A", "MPO", "GBP6", "LOC728744", "FCGR1C",
             "C1QB", "SMARCD3", "S100A8", "DUSP3"),
    down = c("GNG7", "CD79A", "ZNF296", "CXCR5", "CCR6", "CD79B")),
  # All genes higher in TB, as reported in each paper
  Syed_4          = list(up = c("TAP2", "SORT1", "WARS", "ANKRD22"), down = character(0)),
  Autophagy_4     = list(up = c("CASP1", "FAS", "TRIM5", "C5"),       down = character(0)),
  Hu_4            = list(up = c("MYL12A", "EIF1", "GBP5", "SRSF5"),   down = character(0)),
  Roe_3           = list(up = c("BATF2", "GBP5", "SCARF1"),           down = character(0)),  # Roe 2020, Suppl Fig 2C
  Yang_4          = list(up = c("AIM2", "SCO2", "ETV7", "ISG15"),     down = character(0))   # Yang 2026, Section 3.6
)
# Omrani_10 and Berry_OD_86: gene directions not reported, so ssGSEA only
saveRDS(sig_dirs, "data/sig_dirs.rds")

# 4. Direction-aware scores: mean(up genes) - mean(down genes)
alias_map   <- readRDS("data/alias_map_tb.rds")
sig_dirs_tb <- to_dataset(sig_dirs, alias_map)
print(setdiff(unlist(sig_dirs_tb), rownames(gene_expr)))   # genes not on the array

dir_scores <- sapply(sig_dirs_tb, function(d) score_updown(gene_expr, d$up, d$down))

auc_dir <- data.frame(
  signature     = colnames(dir_scores),
  TB_vs_Healthy = apply(dir_scores, 2, function(s) auc_manual(s[group == "TB"], s[group == "Healthy"])),
  TB_vs_Sarcoid = apply(dir_scores, 2, function(s) auc_manual(s[group == "TB"], s[group == "Sarcoidosis"]))
)