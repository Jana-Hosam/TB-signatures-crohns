# =============================================================
# 07_score_IBD_adult.R
# Purpose: score signatures in adult IBD (GSE94648) and compute
#          WHO-aligned specificity against active and inactive Crohn's
# Input:   data/tb_clean.rds, data/tb_gene_expr.rds, data/ibd_clean.rds,
#          data/sig_dirs.rds, data/alias_map_tb.rds, data/alias_map_ibd.rds
# Output:  results/auc_adult_IBD.csv, results/WHO_specificity_table.csv
# =============================================================

library(SummarizedExperiment)
source("functions.R")

tb_clean      <- readRDS("data/tb_clean.rds")
tb_expr       <- readRDS("data/tb_gene_expr.rds")
group_tb      <- colData(tb_clean)$group
alias_map_tb  <- readRDS("data/alias_map_tb.rds")

ibd_clean     <- readRDS("data/ibd_clean.rds")
ibd_expr      <- assay(ibd_clean)
group_ibd     <- colData(ibd_clean)$group
alias_map_ibd <- readRDS("data/alias_map_ibd.rds")

# 1. Keep only genes present in both datasets
sig_dirs <- readRDS("data/sig_dirs.rds")
sig_common <- lapply(sig_dirs, function(d) list(
  up   = common_between(d$up,   alias_map_tb, tb_expr, alias_map_ibd, ibd_expr),
  down = common_between(d$down, alias_map_tb, tb_expr, alias_map_ibd, ibd_expr)))
print(sapply(sig_common, function(d) length(c(d$up, d$down))))

# 2. Direction-aware scores
scores_tb  <- sapply(to_dataset(sig_common, alias_map_tb),  function(d) score_updown(tb_expr,  d$up, d$down))
scores_ibd <- sapply(to_dataset(sig_common, alias_map_ibd), function(d) score_updown(ibd_expr, d$up, d$down))

# 3. AUC against healthy controls
auc_adult <- data.frame(
  TB_vs_Healthy    = apply(scores_tb,  2, function(s) auc_manual(s[group_tb  == "TB"],              s[group_tb  == "Healthy"])),
  CD_active_vs_H   = apply(scores_ibd, 2, function(s) auc_manual(s[group_ibd == "Crohns_Active"],   s[group_ibd == "Healthy"])),
  CD_inactive_vs_H = apply(scores_ibd, 2, function(s) auc_manual(s[group_ibd == "Crohns_Inactive"], s[group_ibd == "Healthy"])),
  UC_active_vs_H   = apply(scores_ibd, 2, function(s) auc_manual(s[group_ibd == "UC_Active"],       s[group_ibd == "Healthy"]))
)
print(round(auc_adult, 3))
write.csv(round(auc_adult, 3), "results/auc_adult_IBD.csv")

# 4. Put both datasets on one scale: z-score relative to each dataset's healthy group
z_tb  <- apply(scores_tb,  2, z_to_healthy, grp = group_tb)
z_ibd <- apply(scores_ibd, 2, z_to_healthy, grp = group_ibd)

# 5. WHO-aligned cut-off: catches 90% of TB patients
# (WHO 2025 minimal target for a single-step test: 90% sensitivity, 80% specificity)
cut90 <- apply(z_tb, 2, function(z) quantile(z[group_tb == "TB"], 0.10))

# Specificity = % of a group below the cut-off
spec <- function(z_mat, grp_vec, grp) {
  100 * colMeans(sweep(z_mat[grp_vec == grp, , drop = FALSE], 2, cut90, "<"))
}
who <- data.frame(
  cutoff_z    = cut90,
  Healthy     = spec(z_ibd, group_ibd, "Healthy"),
  CD_inactive = spec(z_ibd, group_ibd, "Crohns_Inactive"),
  CD_active   = spec(z_ibd, group_ibd, "Crohns_Active"),
  UC_active   = spec(z_ibd, group_ibd, "UC_Active"),
  Sarcoidosis = spec(z_tb,  group_tb,  "Sarcoidosis")
)
print(round(who[order(who$CD_active), ], 1))
write.csv(round(who, 1), "results/WHO_specificity_table.csv")