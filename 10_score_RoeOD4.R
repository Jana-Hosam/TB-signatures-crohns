# =============================================================
# 10_score_RoeOD4.R
# Purpose: exploratory test of Roe_OD_4, a signature built to separate
#          TB from other febrile infections (Roe 2016, JCI Insight)
# Input:   data/tb_gene_expr.rds, data/tb_clean.rds, data/cd_clean.rds,
#          data/ibd_clean.rds, data/msccr_clean.rds
# Output:  results/RoeOD4_exploratory.csv
# =============================================================

library(SummarizedExperiment)
source("functions.R")

tb_expr <- readRDS("data/tb_gene_expr.rds")
tb_grp  <- colData(readRDS("data/tb_clean.rds"))$group
cd      <- readRDS("data/cd_clean.rds")
ibd     <- readRDS("data/ibd_clean.rds")
msccr   <- readRDS("data/msccr_clean.rds")

# 1. Gene directions (Roe 2016, Figure 8A)
# CD177 and HP are higher in other febrile infections, IGJ and CLC higher in TB
roe <- list(up = c("IGJ", "CLC"), down = c("CD177", "HP"))
roe_msccr <- lapply(roe, rename_genes, alias_map = c(IGJ = "JCHAIN"))  # newer symbol in MSCCR

# 2. Scores in each dataset, z-scored against each dataset's healthy group
s_tb  <- score_updown(tb_expr,       roe$up,       roe$down)
s_cd  <- score_updown(assay(cd),     roe$up,       roe$down)
s_ibd <- score_updown(assay(ibd),    roe$up,       roe$down)
s_m   <- score_updown(assay(msccr),  roe_msccr$up, roe_msccr$down)

z_tb  <- z_to_healthy(s_tb,  tb_grp)
z_cd  <- z_to_healthy(s_cd,  cd$group)
z_ibd <- z_to_healthy(s_ibd, ibd$group)
z_m   <- z_to_healthy(s_m,   msccr$group)

# 3. AUC: is TB higher than each comparison group?
# (the signature is meant for TB vs other inflammation, not TB vs healthy)
tb_z <- z_tb[tb_grp == "TB"]
roe_auc <- c(
  TB_vs_Healthy      = auc_manual(tb_z, z_tb[tb_grp == "Healthy"]),
  TB_vs_Pneumonia    = auc_manual(tb_z, z_tb[tb_grp == "Pneumonia"]),
  TB_vs_Sarcoidosis  = auc_manual(tb_z, z_tb[tb_grp == "Sarcoidosis"]),
  TB_vs_CD_paediatric = auc_manual(tb_z, z_cd[cd$group == "Crohns"]),
  TB_vs_CD_active    = auc_manual(tb_z, z_ibd[ibd$group == "Crohns_Active"]),
  TB_vs_CD_mild      = auc_manual(tb_z, z_m[which(msccr$group == "CD_Mild")]),
  TB_vs_CD_severe    = auc_manual(tb_z, z_m[which(msccr$group == "CD_Severe")])
)
print(round(roe_auc, 3))
write.csv(data.frame(AUC = round(roe_auc, 3)), "results/RoeOD4_exploratory.csv")