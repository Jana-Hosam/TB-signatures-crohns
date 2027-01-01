# =============================================================
# 11_load_EPTB.R
# Purpose: test whether signatures detect extrapulmonary TB (EPTB), the
#          closest public proxy for intestinal TB, and how a cut-off tuned
#          to EPTB changes specificity against Crohn's disease
# Input:   data/GSE83456_series_matrix.txt.gz, data/tb_clean.rds,
#          data/sig_dirs.rds, data/alias_map_*.rds,
#          data/msccr_clean.rds, data/ibd_clean.rds
# Output:  data/eptb_clean.rds, results/auc_EPTB_GSE83456.csv,
#          results/WHO_specificity_EPTB_cutoff_*.csv
# =============================================================

library(GEOquery)
library(SummarizedExperiment)
source("functions.R")

# 1. Load GSE83456 (same Illumina HT-12 v4 array as GSE42834)
# Values are log2 and median-centred per probe; the healthy-referenced
# z-score used below removes this per-gene shift
eptb_raw <- getGEO(filename = "data/GSE83456_series_matrix.txt.gz", getGPL = FALSE)
info_e   <- colData(eptb_raw)

# 2. Probes to genes, using the probe annotation from GSE42834
tb_clean  <- readRDS("data/tb_clean.rds")
probe2sym <- rowData(tb_clean)$Symbol
names(probe2sym) <- rownames(tb_clean)

sym_e <- probe2sym[rownames(eptb_raw)]
keep  <- !is.na(sym_e) & sym_e != ""
sums  <- rowsum(assay(eptb_raw)[keep, ], sym_e[keep])
n     <- as.vector(table(sym_e[keep])[rownames(sums)])
eptb_expr <- sums / n
stopifnot(nrow(eptb_expr) == 31334)

# 3. Groups: EPTB 47, healthy 61, pulmonary TB 45, sarcoidosis 49
# (no site of extrapulmonary disease is given in GEO)
group_e <- sub("Blood Human ", "", info_e$source_name_ch1)
group_e[group_e == "Control"] <- "Healthy"
print(table(group_e))
saveRDS(list(expr = eptb_expr, group = group_e), "data/eptb_clean.rds")

# 4. Do the signatures detect EPTB as well as pulmonary TB?
sig_dirs     <- readRDS("data/sig_dirs.rds")
alias_map_tb <- readRDS("data/alias_map_tb.rds")

scores_e <- sapply(to_dataset(sig_dirs, alias_map_tb), function(d) score_updown(eptb_expr, d$up, d$down))
z_e      <- apply(scores_e, 2, z_to_healthy, grp = group_e)
print(round(apply(z_e, 2, function(z) tapply(z, group_e, median)), 1))   # median z per group

auc_e <- t(sapply(colnames(z_e), function(s) c(
  PTB_vs_H    = auc_manual(z_e[group_e == "PTB",  s], z_e[group_e == "Healthy", s]),
  EPTB_vs_H   = auc_manual(z_e[group_e == "EPTB", s], z_e[group_e == "Healthy", s]),
  EPTB_vs_PTB = auc_manual(z_e[group_e == "EPTB", s], z_e[group_e == "PTB", s]))))   # < 0.5: EPTB scores lower
print(round(auc_e, 3))
write.csv(round(auc_e, 3), "results/auc_EPTB_GSE83456.csv")

# 5. Specificity in MSCCR Crohn's with a cut-off set on PTB vs on EPTB
msccr_clean     <- readRDS("data/msccr_clean.rds")
msccr_expr      <- assay(msccr_clean)
group_m         <- colData(msccr_clean)$group
alias_map_msccr <- readRDS("data/alias_map_msccr.rds")

sig_m <- lapply(sig_dirs, function(d) list(
  up   = common_between(d$up,   alias_map_tb, eptb_expr, alias_map_msccr, msccr_expr),
  down = common_between(d$down, alias_map_tb, eptb_expr, alias_map_msccr, msccr_expr)))
z_e_m <- apply(sapply(to_dataset(sig_m, alias_map_tb),    function(d) score_updown(eptb_expr,  d$up, d$down)),
               2, z_to_healthy, grp = group_e)
z_m   <- apply(sapply(to_dataset(sig_m, alias_map_msccr), function(d) score_updown(msccr_expr, d$up, d$down)),
               2, z_to_healthy, grp = group_m)

# Cut-offs that catch 90% of each TB type
cut_ptb  <- apply(z_e_m, 2, function(z) quantile(z[group_e == "PTB"],  0.10))
cut_eptb <- apply(z_e_m, 2, function(z) quantile(z[group_e == "EPTB"], 0.10))

spec_m <- function(cut, grp) {
  100 * colMeans(sweep(z_m[which(group_m == grp), , drop = FALSE], 2, cut, "<"))
}
who_eptb <- data.frame(
  Moderate_PTBcut  = spec_m(cut_ptb,  "CD_Moderate"),
  Moderate_EPTBcut = spec_m(cut_eptb, "CD_Moderate"),
  Severe_PTBcut    = spec_m(cut_ptb,  "CD_Severe"),
  Severe_EPTBcut   = spec_m(cut_eptb, "CD_Severe"))
print(round(who_eptb, 1))
write.csv(round(who_eptb, 1), "results/WHO_specificity_EPTB_cutoff_MSCCR.csv")

# 6. Bootstrap 95% CI for severe CD with the EPTB cut-off
# (resamples EPTB patients only, since the cut-off rests on 47 patients)
set.seed(1)
boot_spec <- replicate(1000, {
  idx   <- sample(which(group_e == "EPTB"), replace = TRUE)
  cut_b <- apply(z_e_m[idx, ], 2, quantile, 0.10)
  spec_m(cut_b, "CD_Severe")
})
ci_eptb <- t(apply(boot_spec, 1, quantile, c(0.025, 0.975)))
ci_table <- round(cbind(Severe_EPTBcut = who_eptb$Severe_EPTBcut, ci_eptb), 1)
print(ci_table)
write.csv(ci_table, "results/WHO_specificity_EPTB_cutoff_MSCCR_CI.csv")

# 7. Replication in active adult Crohn's (GSE94648)
ibd           <- readRDS("data/ibd_clean.rds")
ibd_expr      <- assay(ibd)
group_i       <- ibd$group
alias_map_ibd <- readRDS("data/alias_map_ibd.rds")

sig_i <- lapply(sig_dirs, function(d) list(
  up   = common_between(d$up,   alias_map_tb, eptb_expr, alias_map_ibd, ibd_expr),
  down = common_between(d$down, alias_map_tb, eptb_expr, alias_map_ibd, ibd_expr)))
z_e_i <- apply(sapply(to_dataset(sig_i, alias_map_tb),  function(d) score_updown(eptb_expr, d$up, d$down)),
               2, z_to_healthy, grp = group_e)
z_i   <- apply(sapply(to_dataset(sig_i, alias_map_ibd), function(d) score_updown(ibd_expr,  d$up, d$down)),
               2, z_to_healthy, grp = group_i)

cut_ptb_i  <- apply(z_e_i, 2, function(z) quantile(z[group_e == "PTB"],  0.10))
cut_eptb_i <- apply(z_e_i, 2, function(z) quantile(z[group_e == "EPTB"], 0.10))

spec_i <- function(cut) {
  100 * colMeans(sweep(z_i[which(group_i == "Crohns_Active"), , drop = FALSE], 2, cut, "<"))
}
who_eptb_i <- data.frame(CDactive_PTBcut  = spec_i(cut_ptb_i),
                         CDactive_EPTBcut = spec_i(cut_eptb_i))
print(round(who_eptb_i, 1))
write.csv(round(who_eptb_i, 1), "results/WHO_specificity_EPTB_cutoff_GSE94648.csv")

# 8. Figure: severe CD specificity with pulmonary vs extrapulmonary TB cut-off
fig <- data.frame(sig  = rownames(who_eptb),
                  ptb  = who_eptb$Severe_PTBcut,
                  eptb = who_eptb$Severe_EPTBcut,
                  lo   = ci_eptb[, 1],
                  hi   = ci_eptb[, 2])
fig <- fig[order(fig$eptb), ]
y   <- seq_len(nrow(fig))
png("results/fig_eptb_cutoff_severe.png", width = 2400, height = 1600, res = 250)
par(mar = c(5, 10, 4, 2))
plot(fig$ptb, y, xlim = c(0, 100), ylim = c(0.5, nrow(fig) + 0.7),
     pch = 19, col = "grey60", yaxt = "n",
     xlab = "Specificity against severe Crohn's disease (%)", ylab = "",
     main = "Tuned to extrapulmonary TB, no signature reaches 80% specificity")
axis(2, at = y, labels = fig$sig, las = 1, cex.axis = 0.8)
segments(fig$lo, y, fig$hi, y, col = "steelblue", lwd = 2)
points(fig$eptb, y, pch = 19, col = "steelblue", cex = 1.3)
abline(v = 80, lty = 3, col = "darkred")
text(80, nrow(fig) + 0.5, "WHO minimal 80%", col = "darkred", cex = 0.75, pos = 4)
legend("bottomright",
       legend = c("Pulmonary TB cut-off", "Extrapulmonary TB cut-off (95% CI)"),
       col = c("grey60", "steelblue"), pch = 19, cex = 0.75, bty = "n")
dev.off()

