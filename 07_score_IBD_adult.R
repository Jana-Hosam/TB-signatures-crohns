library(SummarizedExperiment)
setwd("A:/advancedproject")
source("functions.R")

tb_clean      <- readRDS("data/tb_clean.rds")
tb_expr       <- readRDS("data/tb_gene_expr.rds")
group_tb      <- colData(tb_clean)$group
alias_map_tb  <- readRDS("data/alias_map_tb.rds")

ibd_clean     <- readRDS("data/ibd_clean.rds")
ibd_expr      <- assay(ibd_clean)
group_ibd     <- colData(ibd_clean)$group
alias_map_ibd <- readRDS("data/alias_map_ibd.rds")

sig_dirs <- readRDS("data/sig_dirs.rds")
sig_dirs$Roe_OD_4 <- NULL


common2 <- function(g) {
  intersect(genes_available(g, alias_map_tb, tb_expr),
            genes_available(g, alias_map_ibd, ibd_expr))
}
sig_common2 <- lapply(sig_dirs, function(d) list(up = common2(d$up), down = common2(d$down)))
sapply(sig_common2, function(d) length(c(d$up, d$down)))

scores_tb2  <- sapply(to_dataset(sig_common2, alias_map_tb),  function(d) score_updown(tb_expr,  d$up, d$down))
scores_ibd  <- sapply(to_dataset(sig_common2, alias_map_ibd), function(d) score_updown(ibd_expr, d$up, d$down))

auc_adult <- data.frame(
  TB_vs_Healthy     = apply(scores_tb2, 2, function(s) auc_manual(s[group_tb  == "TB"],              s[group_tb  == "Healthy"])),
  CD_active_vs_H    = apply(scores_ibd, 2, function(s) auc_manual(s[group_ibd == "Crohns_Active"],   s[group_ibd == "Healthy"])),
  CD_inactive_vs_H  = apply(scores_ibd, 2, function(s) auc_manual(s[group_ibd == "Crohns_Inactive"], s[group_ibd == "Healthy"])),
  UC_active_vs_H    = apply(scores_ibd, 2, function(s) auc_manual(s[group_ibd == "UC_Active"],       s[group_ibd == "Healthy"]))
)
round(auc_adult, 3)
write.csv(round(auc_adult, 3), "results/auc_adult_IBD.csv")


z_tb  <- apply(scores_tb2, 2, z_to_healthy, grp = group_tb)
z_ibd <- apply(scores_ibd, 2, z_to_healthy, grp = group_ibd)

# WHO-style cutoff: catch 95% of TB patients
cut90 <- apply(z_tb, 2, function(z) quantile(z[group_tb == "TB"], 0.10))

# % of a group BELOW the cutoff = specificity against that group
spec <- function(z_mat, grp_vec, grp) {
  100 * colMeans(sweep(z_mat[grp_vec == grp, , drop = FALSE], 2, cut90, "<"))
}

who <- data.frame(
  cutoff_z         = cut90,
  Healthy          = spec(z_ibd, group_ibd, "Healthy"),
  CD_inactive      = spec(z_ibd, group_ibd, "Crohns_Inactive"),
  CD_active        = spec(z_ibd, group_ibd, "Crohns_Active"),
  UC_active        = spec(z_ibd, group_ibd, "UC_Active"),
  Sarcoidosis      = spec(z_tb,  group_tb,  "Sarcoidosis")
)
round(who[order(who$CD_active), ], 1)

write.csv(round(who, 1), "results/WHO_specificity_table.csv")
round(who, 1)
