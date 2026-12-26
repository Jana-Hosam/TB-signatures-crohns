library(SummarizedExperiment)
setwd("A:/advancedproject")
source("functions.R")
tb_clean <- readRDS("data/tb_clean.rds")
expr <- assay(tb_clean)
summary(as.vector(expr))
sum(is.na(expr))

unique(colData(tb_clean)$data_processing)
unique(colData(tb_clean)$data_processing.1)

symbols <- rowData(tb_clean)$Symbol
keep <- !is.na(symbols) & symbols != ""
sum(!keep)

probe_counts <- table(symbols[keep])
length(probe_counts)
sum(probe_counts > 1)

expr_kept <- expr[keep, ]
sym_kept  <- symbols[keep]

sums <- rowsum(expr_kept, group = sym_kept)

n_probes  <- as.vector(table(sym_kept)[rownames(sums)])
gene_expr <- sums / n_probes
library(TBSignatureProfiler)
focus_sigs_tb <- readRDS("data/focus_sigs_tb.rds")

dim(gene_expr)
gene_expr["GBP5", 1:5]

saveRDS(gene_expr, "data/tb_gene_expr.rds")

scores <- runTBsigProfiler(
  input        = gene_expr,
  signatures   = focus_sigs_tb,
  algorithm    = "ssGSEA",
  outputFormat = "matrix",
  parallel.sz  = 1,
  update_genes = FALSE
)
dim(scores)

sweeney <- (gene_expr["GBP5", ] + gene_expr["DUSP3", ]) / 2 - gene_expr["KLF2", ]

group <- colData(tb_clean)$group
tapply(sweeney, group, median)

boxplot(sweeney ~ group, las = 2, ylab = "Sweeney_OD_3 score")


table(colData(tb_clean)$source_name_ch1)

pos <- sweeney[group == "TB"]
neg <- sweeney[group == "Healthy"]

w <- wilcox.test(pos, neg)$statistic
auc_wilcox <- unname(w) / (length(pos) * length(neg))
auc_wilcox
stopifnot(all.equal(auc_manual(pos, neg), auc_wilcox))

# ---- AUC for all 11 signatures ----
auc_table <- data.frame(
  signature     = rownames(scores),
  TB_vs_Healthy = apply(scores, 1, function(s) auc_manual(s[group == "TB"], s[group == "Healthy"])),
  TB_vs_Sarcoid = apply(scores, 1, function(s) auc_manual(s[group == "TB"], s[group == "Sarcoidosis"]))
)
auc_table[order(-auc_table$TB_vs_Healthy), ]

dir.create("results", showWarnings = FALSE)
write.csv(auc_table, "results/auc_table_TB_ssGSEA.csv", row.names = FALSE)

diff_tb <- rowMeans(gene_expr[, group == "TB"]) - rowMeans(gene_expr[, group == "Healthy"])
round(diff_tb[c("GBP5", "DUSP3", "KLF2")], 2)

small_sigs <- focus_sigs_tb[!names(focus_sigs_tb) %in% c("Berry_OD_86", "Kaforou_27")]
lapply(small_sigs, function(g) round(diff_tb[intersect(g, names(diff_tb))], 2))

# Gene directions from the original papers (up = higher in TB)
# ---- Direction-aware scoring ----
# 1. Gene directions from the original papers (modern gene names)
sig_dirs <- list(
  Sweeney_OD_3    = list(up = c("GBP5", "DUSP3"),             down = "KLF2"),
  Maertzdorf_4    = list(up = c("GBP1", "IFITM3", "P2RY14"),   down = "ID3"),
  PennNich_RISK_6 = list(up = c("GBP2", "FCGR1B", "SERPING1"), down = c("TUBGCP6", "TRMT2A", "SDR39U1")),
  Kaforou_27      = list(
    up   = c("GAS6", "ANKRD22", "LHFPL2", "FCGR1A", "C5", "C1QC", "FLVCR2", "VAMP5",
             "FAM198B", "FCGR1B", "FAM20A", "MPO", "GBP6", "LOC728744", "FCGR1C",
             "C1QB", "SMARCD3", "S100A8", "DUSP3"),
    down = c("GNG7", "CD79A", "ZNF296", "CXCR5", "CCR6", "CD79B"))
)

# Signatures where all genes go up in TB (from the papers)
sig_dirs$Syed_4      <- list(up = c("TAP2", "SORT1", "WARS", "ANKRD22"), down = character(0))
sig_dirs$Autophagy_4 <- list(up = c("CASP1", "FAS", "TRIM5", "C5"),       down = character(0))
sig_dirs$Hu_4        <- list(up = c("MYL12A", "EIF1", "GBP5", "SRSF5"),   down = character(0))
sig_dirs$Roe_3       <- list(up = c("BATF2", "GBP5", "SCARF1"),           down = character(0))  # Roe 2020 Suppl Fig 2C
# Yang: all 4 up in TB by expression (Section 3.6); model weights not published
sig_dirs$Yang_4      <- list(up = c("AIM2", "SCO2", "ETV7", "ISG15"),     down = character(0))

# Omrani_10 and Berry_OD_86: gene directions not reported -> ssGSEA only
# 2. Convert to the array's gene names
alias_map   <- readRDS("data/alias_map_tb.rds")
sig_dirs_tb <- lapply(sig_dirs, function(d) {
  list(up = rename_genes(d$up, alias_map), down = rename_genes(d$down, alias_map))
})
setdiff(unlist(sig_dirs_tb), rownames(gene_expr))

# 3. Scores
dir_scores <- sapply(sig_dirs_tb, function(d) score_updown(gene_expr, d$up, d$down))
dim(dir_scores)

# 4. AUC
# 4. AUC
auc_dir <- data.frame(
  signature     = colnames(dir_scores),
  TB_vs_Healthy = apply(dir_scores, 2, function(s) auc_manual(s[group == "TB"], s[group == "Healthy"])),
  TB_vs_Sarcoid = apply(dir_scores, 2, function(s) auc_manual(s[group == "TB"], s[group == "Sarcoidosis"]))
)
auc_dir

write.csv(auc_dir, "results/auc_table_TB_direction.csv", row.names = FALSE)
saveRDS(sig_dirs, "data/sig_dirs.rds")
