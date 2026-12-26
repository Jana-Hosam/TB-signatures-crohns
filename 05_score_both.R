library(SummarizedExperiment)
setwd("A:/advancedproject")
source("functions.R")

# TB data
tb_clean     <- readRDS("data/tb_clean.rds")
tb_expr      <- readRDS("data/tb_gene_expr.rds")
group_tb     <- colData(tb_clean)$group
alias_map_tb <- readRDS("data/alias_map_tb.rds")

# Crohn's data
cd_clean     <- readRDS("data/cd_clean.rds")
cd_expr      <- assay(cd_clean)
group_cd     <- colData(cd_clean)$group
alias_map_cd <- readRDS("data/alias_map_cd.rds")

# Signature directions
sig_dirs <- readRDS("data/sig_dirs.rds")
common <- function(g) {
  intersect(genes_available(g, alias_map_tb, tb_expr),
            genes_available(g, alias_map_cd, cd_expr))
}

sig_dirs_common <- lapply(sig_dirs, function(d) {
  list(up = common(d$up), down = common(d$down))
})
n_before <- sapply(sig_dirs, function(d) length(c(d$up, d$down)))
n_after  <- sapply(sig_dirs_common, function(d) length(c(d$up, d$down)))
data.frame(before = n_before, after = n_after)


sig_tb <- to_dataset(sig_dirs_common, alias_map_tb)
sig_cd <- to_dataset(sig_dirs_common, alias_map_cd)



scores_tb <- sapply(sig_tb, function(d) score_updown(tb_expr, d$up, d$down))
scores_cd <- sapply(sig_cd, function(d) score_updown(cd_expr, d$up, d$down))
dim(scores_tb)
dim(scores_cd)

auc_both <- data.frame(
  TB_vs_Healthy     = apply(scores_tb, 2, function(s) auc_manual(s[group_tb == "TB"],     s[group_tb == "Healthy"])),
  TB_vs_Sarcoid     = apply(scores_tb, 2, function(s) auc_manual(s[group_tb == "TB"],     s[group_tb == "Sarcoidosis"])),
  Crohns_vs_Healthy = apply(scores_cd, 2, function(s) auc_manual(s[group_cd == "Crohns"], s[group_cd == "Healthy"]))
)
round(auc_both, 3)
write.csv(round(auc_both, 3), "results/auc_both_datasets.csv")
ci_cd <- t(apply(scores_cd, 2, function(s) {
  auc_ci(s[group_cd == "Crohns"], s[group_cd == "Healthy"])
}))
round(ci_cd, 3)

hedges_g(c(3, 4, 5), c(1, 2, 3))

g_table <- data.frame(
  g_TB     = apply(scores_tb, 2, function(s) hedges_g(s[group_tb == "TB"],     s[group_tb == "Healthy"])),
  g_Crohns = apply(scores_cd, 2, function(s) hedges_g(s[group_cd == "Crohns"], s[group_cd == "Healthy"]))
)
g_table$mimic_pct <- 100 * g_table$g_Crohns / g_table$g_TB
round(g_table[order(-g_table$mimic_pct), ], 2)
write.csv(round(g_table, 2), "results/effect_size_TB_vs_Crohns.csv")
disease_groups <- c("Crohns", "UC", "JIA_oligo", "JIA_poly", "JIA_systemic")
g_all <- sapply(disease_groups, function(grp) {
  apply(scores_cd, 2, function(s) hedges_g(s[group_cd == grp], s[group_cd == "Healthy"]))
})
round(g_all, 2)
mimic_all <- 100 * g_all / g_table$g_TB
round(mimic_all, 0)
write.csv(round(g_all, 2),     "results/effect_size_all_diseases.csv")
write.csv(round(mimic_all, 0), "results/mimic_pct_all_diseases.csv")
all_genes <- unique(unlist(sig_dirs_common))
length(all_genes)
gene_tb <- rename_genes(all_genes, alias_map_tb)
gene_cd <- rename_genes(all_genes, alias_map_cd)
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
round_df <- function(df) { df[sapply(df, is.numeric)] <- round(df[sapply(df, is.numeric)], 2); df }
head(round_df(g_gene), 15)
tail(round_df(g_gene), 10)
write.csv(round_df(g_gene), "results/gene_level_effect_sizes.csv", row.names = FALSE)


ifn_genes     <- c("GBP1", "GBP2", "GBP5", "GBP6", "BATF2", "ETV7", "SERPING1",
                   "AIM2", "ISG15", "SCARF1", "IFITM3")
myeloid_genes <- c("FCGR1A", "FCGR1B", "FCGR1C", "ANKRD22", "S100A8")
bcell_genes   <- c("CD79A", "CD79B", "CXCR5", "CCR6")
risk6_ref     <- c("TRMT2A", "TUBGCP6", "SDR39U1")

g_gene$class <- ifelse(g_gene$gene %in% ifn_genes,     "Interferon",
                       ifelse(g_gene$gene %in% myeloid_genes, "Myeloid / CD64",
                              ifelse(g_gene$gene %in% bcell_genes,   "B cell",
                                     ifelse(g_gene$gene %in% risk6_ref,     "RISK6 down genes", "Other"))))
table(g_gene$class)
cols <- c("Interferon" = "red", "Myeloid / CD64" = "orange",
          "B cell" = "blue", "RISK6 down genes" = "purple", "Other" = "grey60")


plot(g_gene$g_TB, g_gene$g_Crohns,
     col = cols[g_gene$class], pch = 19,
     xlab = "Effect size in TB (g, TB vs healthy)",
     ylab = "Effect size in Crohn's (g, Crohn's vs healthy)",
     main = "Which TB signature genes are mimicked by Crohn's disease?")
abline(h = 0, v = 0, lty = 2, col = "grey")
abline(a = 0, b = 1, lty = 3)
text(g_gene$g_TB, g_gene$g_Crohns, labels = g_gene$gene, pos = 4, cex = 0.55)
legend("topleft", legend = names(cols), col = cols, pch = 19, cex = 0.8)
cor(g_gene$g_TB, g_gene$g_Crohns)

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
fp_table <- data.frame(
  TB_detected     = apply(scores_tb, 2, flag_rate, grp = group_tb, target = "TB"),
  Sarcoid_flagged = apply(scores_tb, 2, flag_rate, grp = group_tb, target = "Sarcoidosis"),
  Crohns_flagged  = apply(scores_cd, 2, flag_rate, grp = group_cd, target = "Crohns"),
  UC_flagged      = apply(scores_cd, 2, flag_rate, grp = group_cd, target = "UC")
)
round(fp_table[order(-fp_table$Crohns_flagged), ])
fp_table["Yang_4", ]
