# =============================================================
# CBIO311 Capstone - Step 01: TB signatures
# Question: Do TB blood signatures misclassify Crohn's disease as TB?
# =============================================================

install.packages("BiocManager")
BiocManager::install(c("GEOquery", "TBSignatureProfiler"))
library(TBSignatureProfiler)

BiocManager::version()                  # Bioconductor release -> 3.24
packageVersion("TBSignatureProfiler")   # package version      -> 1.26.0

# ---- 2. Published signatures from the package ----
data("TBsignatures")
length(TBsignatures)                    # 80 signatures

# (exploration only: how we found RISK6's exact name)
# grep("RISK", names(TBsignatures), value = TRUE)

# ---- 3. Newer signatures NOT in the package (added by hand) ----
# Gene lists copied from the original papers (cite each one in the report)
new_sigs <- list(
  Syed_4      = c("TAP2", "SORT1", "WARS", "ANKRD22"),            # Diagnostics 2026
  Omrani_10   = c("BATF2", "FAM20A", "FBLN2", "AK5", "VAMP5",
                  "MMP8", "KLHDC8B", "LINC00402", "DEFA3", "GBP6"),# Front Microbiol 2025
  Autophagy_4 = c("CASP1", "FAS", "TRIM5", "C5"),                 # Front Cell Infect Microbiol 2025
  Yang_4      = c("AIM2", "SCO2", "ETV7", "ISG15"),               # Frontiers 2026 (ATB vs LTBI)
  Hu_4        = c("MYL12A", "EIF1", "GBP5", "SRSF5")              # Microbiol Spectr 2026 (neutrophils)
)

# ---- 4. Combine: package + new ----
all_sigs <- c(TBsignatures, new_sigs)
length(all_sigs)                        # should be 85

# ---- 5. Focus signatures for detailed analysis ----
focus_sigs <- c(
  # established (from the package)
  "Sweeney_OD_3", "Roe_3", "Maertzdorf_4",
  "Berry_OD_86", "Kaforou_27", "PennNich_RISK_6",
  # newer (added by hand)
  "Syed_4", "Omrani_10", "Autophagy_4", "Yang_4", "Hu_4"
)

# all present? (should be 11 TRUEs)
focus_sigs %in% names(all_sigs)

# number of genes in each
sapply(all_sigs[focus_sigs], length)

# show the genes of the focus signatures (skip the two big ones)
all_sigs[setdiff(focus_sigs, c("Berry_OD_86", "Kaforou_27"))]
saveRDS(all_sigs[focus_sigs], "data/focus_sigs.rds")



TBsignatures$Roe_OD_4
c("IGJ","JCHAIN","CLC","HP","CD177") %in% rownames(gene_expr)
genes_check <- c("IGJ","JCHAIN","CLC","HP","CD177")

cd    <- readRDS("data/cd_clean.rds")
ibd   <- readRDS("data/ibd_clean.rds")
msccr <- readRDS("data/msccr_clean.rds")

genes_check %in% rownames(cd)
genes_check %in% rownames(ibd)
genes_check %in% rownames(msccr)

