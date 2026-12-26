# =============================================================
# 05_score_both.R
# Purpose: compare TB (GSE42834) and paediatric Crohn's disease (GSE112057)
#          on the same genes: AUC, effect sizes and gene-level effects
# Input:   data/tb_clean.rds, data/tb_gene_expr.rds, data/cd_clean.rds,
#          data/sig_dirs.rds, data/alias_map_tb.rds, data/alias_map_cd.rds
# Output:  results/auc_both_datasets.csv, results/effect_size_*.csv,
#          results/mimic_pct_all_diseases.csv, results/gene_level_effect_sizes.csv,
#          results/fig_gene_effects_TB_vs_Crohns.png
# =============================================================

library(SummarizedExperiment)
source("functions.R")

tb_clean     <- readRDS("data/tb_clean.rds")
tb_expr      <- readRDS("data/tb_gene_expr.rds")
group_tb     <- colData(tb_clean)$group
alias_map_tb <- readRDS("data/alias_map_tb.rds")

cd_clean     <- readRDS("data/cd_clean.rds")
cd_expr      <- assay(cd_clean)
group_cd     <- colData(cd_clean)$group
alias_map_cd <- readRDS("data/alias_map_cd.rds")

# 1. Keep only genes present in both datasets
sig_dirs <- readRDS("data/sig_dirs.rds")
sig_dirs_common <- lapply(sig_dirs, function(d) list(
  up   = common_between(d$up,   alias_map_tb, tb_expr, alias_map_cd, cd_expr),
  down = common_between(d$down, alias_map_tb, tb_expr, alias_map_cd, cd_expr)))

n_before <- sapply(sig_dirs,        function(d) length(c(d$up, d$down)))
n_after  <- sapply(sig_dirs_common, function(d) length(c(d$up, d$down)))
print(data.frame(before = n_before, after = n_after))

# 2. Direction-aware scores in each dataset
sig_tb <- to_dataset(sig_dirs_common, alias_map_tb)
sig_cd <- to_dataset(sig_dirs_common, alias_map_cd)
scores_tb <- sapply(sig_tb, function(d) score_updown(tb_expr, d$up, d$down))
scores_cd <- sapply(sig_cd, function(d) score_updown(cd_expr, d$up, d$down))

# 3. AUC, with bootstrap 95% CI for Crohn's vs healthy
ci_cd <- t(apply(scores_cd, 2, function(s) auc_ci(s[group_cd == "Crohns"], s[group_cd == "Healthy"])))
auc_both <- data.frame(
  TB_vs_Healthy     = apply(scores_tb, 2, function(s) auc_manual(s[group_tb == "TB"], s[group_tb == "Healthy"])),
  TB_vs_Sarcoid     = apply(scores_tb, 2, function(s) auc_manual(s[group_tb == "TB"], s[group_tb == "Sarcoidosis"])),
  Crohns_vs_Healthy = ci_cd[, "auc"],
  CI_lower          = ci_cd[, "lower"],
  CI_upper          = ci_cd[, "upper"]
)
print(round(auc_both, 3))
write.csv(round(auc_both, 3), "results/auc_both_datasets.csv")

# 4. Effect sizes (Hedges' g) and how much each disease mimics TB
# mimic % = g(disease vs healthy) / g(TB vs healthy) * 100
g_table <- data.frame(
  g_TB     = apply(scores_tb, 2, function(s) hedges_g(s[group_tb == "TB"],     s[group_tb == "Healthy"])),
  g_Crohns = apply(scores_cd, 2, function(s) hedges_g(s[group_cd == "Crohns"], s[group_cd == "Healthy"]))
)
g_table$mimic_pct <- 100 * g_table$g_Crohns / g_table$g_TB
write.csv(round(g_table, 2), "results/effect_size_TB_vs_Crohns.csv")

disease_groups <- c("Crohns", "UC", "JIA_oligo", "JIA_poly", "JIA_systemic")
g_all <- sapply(disease_groups, function(grp) {
  apply(scores_cd, 2, function(s) hedges_g(s[group_cd == grp], s[group_cd == "Healthy"]))
})
mimic_all <- 100 * g_all / g_table$g_TB
print(round(mimic_all, 0))
write.csv(round(g_all, 2),     "results/effect_size_all_diseases.csv")
write.csv(round(mimic_all, 0), "results/mimic_pct_all_diseases.csv")

# 5. Gene-level effect sizes in TB, Crohn's and UC
all_genes <- unique(unlist(sig_dirs_common))
gene_tb   <- rename_genes(all_genes, alias_map_tb)
gene_cd   <- rename_genes(all_genes, alias_map_cd)

g_one <- function(expr, genes, grp_vec, grp) {
  sapply(genes, function(g) hedges_g(expr[g, grp_vec == grp], expr[g, grp_vec == "Healthy"]))
}
g_gene <- data.frame(
  gene     = all_genes,
  g_TB     = g_one(tb_expr, gene_tb, group_tb, "TB"),
  g_Crohns = g_one(cd_expr, gene_cd, group_cd, "Crohns"),
  g_UC     = g_one(cd_expr, gene_cd, group_cd, "UC"),
  row.names = NULL
)
g_gene <- g_gene[order(-g_gene$g_Crohns), ]
g_gene[, -1] <- round(g_gene[, -1], 2)
write.csv(g_gene, "results/gene_level_effect_sizes.csv", row.names = FALSE)

# 6. Figure: gene effects in TB vs Crohn's, coloured by gene class
ifn_genes     <- c("GBP1", "GBP2", "GBP5", "GBP6", "BATF2", "ETV7", "SERPING1",
                   "AIM2", "ISG15", "SCARF1", "IFITM3")
myeloid_genes <- c("FCGR1A", "FCGR1B", "FCGR1C", "ANKRD22", "S100A8")
bcell_genes   <- c("CD79A", "CD79B", "CXCR5", "CCR6")
risk6_down    <- c("TRMT2A", "TUBGCP6", "SDR39U1")

g_gene$class <- ifelse(g_gene$gene %in% ifn_genes,     "Interferon",
                       ifelse(g_gene$gene %in% myeloid_genes, "Myeloid / CD64",
                              ifelse(g_gene$gene %in% bcell_genes,   "B cell",
                                     ifelse(g_gene$gene %in% risk6_down,    "RISK6 down genes", "Other"))))
cols <- c("Interferon" = "red", "Myeloid / CD64" = "orange",
          "B cell" = "blue", "RISK6 down genes" = "purple", "Other" = "grey60")

print(cor(g_gene$g_TB, g_gene$g_Crohns))

png("results/fig_gene_effects_TB_vs_Crohns.png", width = 2400, height = 1600, res = 250)
plot(g_gene$g_TB, g_gene$g_Crohns,
     col = cols[g_gene$class], pch = 19, xlim = c(-2.3, 5.8),
     xlab = "Effect size in TB (g, TB vs healthy)",
     ylab = "Effect size in Crohn's (g, Crohn's vs healthy)",
     main = "Which TB signature genes are mimicked by Crohn's disease?")
abline(h = 0, v = 0, lty = 2, col = "grey")
abline(a = 0, b = 1, lty = 3)
text(g_gene$g_TB, g_gene$g_Crohns, labels = g_gene$gene, pos = 4, cex = 0.5)
legend("topleft", legend = names(cols), col = cols, pch = 19, cex = 0.75)
dev.off()

