# =============================================================
# 09_score_MSCCR.R
# Purpose: WHO-aligned specificity of TB signatures across Crohn's
#          disease endoscopic severity (MSCCR, GSE186507)
# Input:   data/tb_clean.rds, data/tb_gene_expr.rds, data/msccr_clean.rds,
#          data/sig_dirs.rds, data/alias_map_tb.rds, data/alias_map_msccr.rds
# Output:  results/WHO_specificity_by_severity_MSCCR.csv,
#          results/fig_dose_response_specificity.png
# =============================================================

library(SummarizedExperiment)
source("functions.R")

tb_clean     <- readRDS("data/tb_clean.rds")
tb_expr      <- readRDS("data/tb_gene_expr.rds")
group_tb     <- colData(tb_clean)$group
alias_map_tb <- readRDS("data/alias_map_tb.rds")

msccr_clean     <- readRDS("data/msccr_clean.rds")
msccr_expr      <- assay(msccr_clean)
group_m         <- colData(msccr_clean)$group
alias_map_msccr <- readRDS("data/alias_map_msccr.rds")

# 1. Keep only genes present in both datasets
sig_dirs <- readRDS("data/sig_dirs.rds")
sig_common <- lapply(sig_dirs, function(d) list(
  up   = common_between(d$up,   alias_map_tb, tb_expr, alias_map_msccr, msccr_expr),
  down = common_between(d$down, alias_map_tb, tb_expr, alias_map_msccr, msccr_expr)))
print(sapply(sig_common, function(d) length(c(d$up, d$down))))

# 2. Direction-aware scores, z-scored against each dataset's healthy group
scores_tb <- sapply(to_dataset(sig_common, alias_map_tb),    function(d) score_updown(tb_expr,    d$up, d$down))
scores_m  <- sapply(to_dataset(sig_common, alias_map_msccr), function(d) score_updown(msccr_expr, d$up, d$down))
z_tb <- apply(scores_tb, 2, z_to_healthy, grp = group_tb)
z_m  <- apply(scores_m,  2, z_to_healthy, grp = group_m)

# 3. Cut-off at 90% TB sensitivity, then specificity in each severity group
cut90 <- apply(z_tb, 2, function(z) quantile(z[group_tb == "TB"], 0.10))

spec_m <- function(grp) {
  100 * colMeans(sweep(z_m[which(group_m == grp), , drop = FALSE], 2, cut90, "<"))
}
levels_cd <- c("Healthy", "CD_Inactive", "CD_Mild", "CD_Moderate", "CD_Severe")
who_m <- sapply(levels_cd, spec_m)
print(round(who_m, 1))
write.csv(round(who_m, 1), "results/WHO_specificity_by_severity_MSCCR.csv")

# 4. Figure: specificity by severity, with the WHO minimal target
sig_cols <- c("#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e",
              "#e6ab02", "#a6761d", "#666666", "#e41a1c")
png("results/fig_dose_response_specificity.png", width = 2400, height = 1600, res = 250)
matplot(1:5, t(who_m), type = "b", pch = 19, lty = 1, col = sig_cols,
        xaxt = "n", ylim = c(60, 100),
        xlab = "Crohn's disease endoscopic severity",
        ylab = "Specificity at 90% TB sensitivity (%)",
        main = "TB signature specificity falls with Crohn's disease severity")
axis(1, at = 1:5, padj = 0.5,
     labels = c("Healthy\n(n=209)", "Inactive\n(n=133)", "Mild\n(n=144)",
                "Moderate\n(n=113)", "Severe\n(n=42)"))
abline(h = 80, lty = 3, col = "darkred")
text(1.5, 81.5, "WHO minimal (80%)", col = "darkred", cex = 0.75)
legend("bottomleft", legend = rownames(who_m), col = sig_cols,
       pch = 19, lty = 1, cex = 0.7, bty = "n")
dev.off()