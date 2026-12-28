# Purpose: PCA quality control of the MSCCR blood RNA-seq data
# Input:   data/msccr_clean.rds
# Output:  results/fig_pca_msccr.png

library(SummarizedExperiment)

# 1. Load data and keep Healthy + Crohn's samples
msccr <- readRDS("data/msccr_clean.rds")
keep  <- !is.na(msccr$group) & grepl("^CD|Healthy", msccr$group)
msccr <- msccr[, keep]
expr  <- assay(msccr, "log2cpm")
stopifnot(ncol(expr) == 641)

# 2. Keep the 2,000 most variable genes
gene_var <- apply(expr, 1, var)
top      <- order(gene_var, decreasing = TRUE)[1:2000]
expr_top <- expr[top, ]

# 3. Run PCA
pca <- prcomp(t(expr_top), scale. = TRUE)
pct <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)

# 4. Flag outlier samples (more than 3 SD from the mean on PC1 or PC2)
pc1 <- pca$x[, 1]
pc2 <- pca$x[, 2]
outlier <- abs(pc1 - mean(pc1)) > 3 * sd(pc1) |
  abs(pc2 - mean(pc2)) > 3 * sd(pc2)
cat("Outlier samples:", sum(outlier), "of", length(outlier), "\n")

# 5. Plot PC1 vs PC2, coloured by group
grp  <- factor(msccr$group,
               levels = c("Healthy", "CD_Inactive", "CD_Mild", "CD_Moderate", "CD_Severe"))
cols <- c("grey60", "#F6C9BC", "#EE9A82", "#D9603F", "#8E2A17")

png("results/fig_pca_msccr.png", width = 1800, height = 1500, res = 250)
plot(pc1, pc2, col = cols[grp], pch = 16, cex = 0.7,
     xlab = paste0("PC1 (", pct[1], "%)"), ylab = paste0("PC2 (", pct[2], "%)"),
     main = "PCA of MSCCR blood RNA-seq (top 2,000 variable genes)")
points(pc1[outlier], pc2[outlier], pch = 1, cex = 1.6, lwd = 1.5)
legend("topright", legend = c(levels(grp), "Outlier (>3 SD)"),
       col = c(cols, "black"), pch = c(rep(16, 5), 1), bty = "n", cex = 0.8)
dev.off()

