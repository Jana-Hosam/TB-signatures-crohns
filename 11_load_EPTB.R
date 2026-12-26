library(GEOquery)
library(SummarizedExperiment)
source("functions.R")

eptb_raw <- getGEO(filename = "data/GSE83456_series_matrix.txt.gz", getGPL = FALSE)
eptb_raw

info_e <- colData(eptb_raw)
cols <- grep("characteristics|source", colnames(info_e), value = TRUE)
for (col in cols) {
  cat("\n==", col, "\n")
  print(table(info_e[[col]], useNA = "ifany"))
}

head(info_e$title, 10)
unique(info_e$description)
unique(info_e$data_processing)
summary(as.vector(assay(eptb_raw)[1:1000, ]))
summary(apply(assay(eptb_raw)[1:1000, ], 1, median))
tb_clean <- readRDS("data/tb_clean.rds")
colnames(rowData(tb_clean))
probe2sym <- rowData(tb_clean)$Symbol
names(probe2sym) <- rownames(tb_clean)
sym_e <- probe2sym[rownames(eptb_raw)]
keep <- !is.na(sym_e) & sym_e != ""
table(keep)
expr_e <- assay(eptb_raw)[keep, ]
sym_k  <- sym_e[keep]
sums   <- rowsum(expr_e, sym_k)
n      <- as.vector(table(sym_k)[rownames(sums)])
eptb_expr <- sums / n
dim(eptb_expr)
group_e <- sub("Blood Human ", "", info_e$source_name_ch1)
group_e[group_e == "Control"] <- "Healthy"
table(group_e)
saveRDS(list(expr = eptb_expr, group = group_e), "data/eptb_clean.rds")
sig_dirs <- readRDS("data/sig_dirs.rds")
sig_dirs$Roe_OD_4 <- NULL
alias_map_tb <- readRDS("data/alias_map_tb.rds")
sig_e <- to_dataset(sig_dirs, alias_map_tb)
scores_e <- sapply(sig_e, function(d) score_updown(eptb_expr, d$up, d$down))
z_e <- apply(scores_e, 2, z_to_healthy, grp = group_e)
round(apply(z_e, 2, function(z) tapply(z, group_e, median)), 1)
auc_e <- t(sapply(colnames(z_e), function(s) c(
  PTB_vs_H    = auc_manual(z_e[group_e == "PTB",  s], z_e[group_e == "Healthy", s]),
  EPTB_vs_H   = auc_manual(z_e[group_e == "EPTB", s], z_e[group_e == "Healthy", s]),
  EPTB_vs_PTB = auc_manual(z_e[group_e == "EPTB", s], z_e[group_e == "PTB", s]))))
round(auc_e, 3)
msccr_clean     <- readRDS("data/msccr_clean.rds")
msccr_expr      <- assay(msccr_clean)
group_m         <- colData(msccr_clean)$group
alias_map_msccr <- readRDS("data/alias_map_msccr.rds")

sig_cm <- lapply(sig_dirs, function(d) list(
  up   = common_between(d$up,   alias_map_tb, eptb_expr, alias_map_msccr, msccr_expr),
  down = common_between(d$down, alias_map_tb, eptb_expr, alias_map_msccr, msccr_expr)))
sc_e2 <- sapply(to_dataset(sig_cm, alias_map_tb),    function(d) score_updown(eptb_expr,  d$up, d$down))
sc_m2 <- sapply(to_dataset(sig_cm, alias_map_msccr), function(d) score_updown(msccr_expr, d$up, d$down))
z_e2 <- apply(sc_e2, 2, z_to_healthy, grp = group_e)
z_m2 <- apply(sc_m2, 2, z_to_healthy, grp = group_m)
cut_ptb  <- apply(z_e2, 2, function(z) quantile(z[group_e == "PTB"],  0.10))
cut_eptb <- apply(z_e2, 2, function(z) quantile(z[group_e == "EPTB"], 0.10))

spec_at <- function(cut, grp) {
  100 * colMeans(sweep(z_m2[which(group_m == grp), , drop = FALSE], 2, cut, "<"))
}
who_eptb <- data.frame(
  Moderate_PTBcut  = spec_at(cut_ptb,  "CD_Moderate"),
  Moderate_EPTBcut = spec_at(cut_eptb, "CD_Moderate"),
  Severe_PTBcut    = spec_at(cut_ptb,  "CD_Severe"),
  Severe_EPTBcut   = spec_at(cut_eptb, "CD_Severe"))
round(who_eptb, 1)
write.csv(round(auc_e, 3), "results/auc_EPTB_GSE83456.csv")
write.csv(round(who_eptb, 1), "results/WHO_specificity_EPTB_cutoff_MSCCR.csv")

set.seed(1)
boot_spec <- replicate(1000, {
  idx <- sample(which(group_e == "EPTB"), replace = TRUE)
  cut_b <- apply(z_e2[idx, ], 2, quantile, 0.10)
  spec_at(cut_b, "CD_Severe")
})
ci_eptb <- t(apply(boot_spec, 1, quantile, c(0.025, 0.975)))
round(cbind(Severe_EPTBcut = who_eptb$Severe_EPTBcut, ci_eptb), 1)
ibd      <- readRDS("data/ibd_clean.rds")
ibd_expr <- assay(ibd)
group_i  <- ibd$group
alias_map_ibd <- readRDS("data/alias_map_ibd.rds")

sig_ci <- lapply(sig_dirs, function(d) list(
  up   = common_between(d$up,   alias_map_tb, eptb_expr, alias_map_ibd, ibd_expr),
  down = common_between(d$down, alias_map_tb, eptb_expr, alias_map_ibd, ibd_expr)))
sc_e3 <- sapply(to_dataset(sig_ci, alias_map_tb),  function(d) score_updown(eptb_expr, d$up, d$down))
sc_i  <- sapply(to_dataset(sig_ci, alias_map_ibd), function(d) score_updown(ibd_expr,  d$up, d$down))
z_e3 <- apply(sc_e3, 2, z_to_healthy, grp = group_e)
z_i  <- apply(sc_i,  2, z_to_healthy, grp = group_i)

cut_ptb3  <- apply(z_e3, 2, function(z) quantile(z[group_e == "PTB"],  0.10))
cut_eptb3 <- apply(z_e3, 2, function(z) quantile(z[group_e == "EPTB"], 0.10))
spec_i <- function(cut) {
  100 * colMeans(sweep(z_i[which(group_i == "Crohns_Active"), , drop = FALSE], 2, cut, "<"))
}
who_eptb_i <- data.frame(CDactive_PTBcut = spec_i(cut_ptb3), CDactive_EPTBcut = spec_i(cut_eptb3))
round(who_eptb_i, 1)

write.csv(round(who_eptb_i, 1), "results/WHO_specificity_EPTB_cutoff_GSE94648.csv")
write.csv(round(cbind(Severe_EPTBcut = who_eptb$Severe_EPTBcut, ci_eptb), 1),
          "results/WHO_specificity_EPTB_cutoff_MSCCR_CI.csv")
