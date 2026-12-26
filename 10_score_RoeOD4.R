source("functions.R")
library(SummarizedExperiment)

sig_dirs <- readRDS("data/sig_dirs.rds")
sig_dirs$Roe_OD_4 <- list(up = c("IGJ","CLC"), down = c("CD177","HP"))
saveRDS(sig_dirs, "data/sig_dirs.rds")
roe <- sig_dirs$Roe_OD_4

tb_expr <- readRDS("data/tb_gene_expr.rds")
tb_grp  <- colData(readRDS("data/tb_clean.rds"))$group

s_tb <- score_updown(tb_expr, roe$up, roe$down)
tapply(s_tb, tb_grp, median)
auc_manual(s_tb[tb_grp == "TB"], s_tb[tb_grp == "Healthy"])

s_cd <- score_updown(assay(cd), roe$up, roe$down)
tapply(s_cd, cd$group, median)

s_ibd <- score_updown(assay(ibd), roe$up, roe$down)
tapply(s_ibd, ibd$group, median)

roe_m <- lapply(roe, rename_genes, alias_map = c(IGJ = "JCHAIN"))
s_m <- score_updown(assay(msccr), roe_m$up, roe_m$down)
tapply(s_m, msccr$group, median)

z_tb_roe  <- z_to_healthy(s_tb,  tb_grp)
z_cd_roe  <- z_to_healthy(s_cd,  cd$group)
z_ibd_roe <- z_to_healthy(s_ibd, ibd$group)
z_m_roe   <- z_to_healthy(s_m,   msccr$group)

auc_manual(z_tb[tb_grp == "TB"], z_tb[tb_grp == "Pneumonia"])
auc_manual(z_tb[tb_grp == "TB"], z_tb[tb_grp == "Sarcoidosis"])
auc_manual(z_tb[tb_grp == "TB"], z_cd[cd$group == "Crohns"])
auc_manual(z_tb[tb_grp == "TB"], z_ibd[ibd$group == "Crohns_Active"])
auc_manual(z_tb[tb_grp == "TB"], z_m[which(msccr$group == "CD_Mild")])
auc_manual(z_tb[tb_grp == "TB"], z_m[which(msccr$group == "CD_Severe")])

