# =============================================================
# 01_signatures.R
# Purpose: collect the TB blood signatures used in this project
# Input:   TBSignatureProfiler package (80 published signatures)
# Output:  data/focus_sigs.rds (11 focus signatures)
# =============================================================

library(TBSignatureProfiler)

# Record versions used (Bioconductor 3.24, TBSignatureProfiler 1.26.0)
print(BiocManager::version())
print(packageVersion("TBSignatureProfiler"))

# 1. Published signatures from the package 
data("TBsignatures")
print(length(TBsignatures))   # 80 signatures

# 2. Newer signatures not in the package 
# Gene lists copied from the original papers
new_sigs <- list(
  Syed_4      = c("TAP2", "SORT1", "WARS", "ANKRD22"),             # Syed 2026, Diagnostics
  Omrani_10   = c("BATF2", "FAM20A", "FBLN2", "AK5", "VAMP5",
                  "MMP8", "KLHDC8B", "LINC00402", "DEFA3", "GBP6"), # Omrani 2025, Front Microbiol
  Autophagy_4 = c("CASP1", "FAS", "TRIM5", "C5"),                  # Ren 2025, Front Cell Infect Microbiol
  Yang_4      = c("AIM2", "SCO2", "ETV7", "ISG15"),                # Yang 2026, Front Microbiol
  Hu_4        = c("MYL12A", "EIF1", "GBP5", "SRSF5")               # Hu 2026, Microbiol Spectr
)

# 3. Combine package and new signatures 
all_sigs <- c(TBsignatures, new_sigs)
stopifnot(length(all_sigs) == 85)

# 4. Focus signatures for detailed analysis 
focus_sigs <- c(
  # established (from the package)
  "Sweeney_OD_3", "Roe_3", "Maertzdorf_4",
  "Berry_OD_86", "Kaforou_27", "PennNich_RISK_6",
  # newer (added by hand)
  "Syed_4", "Omrani_10", "Autophagy_4", "Yang_4", "Hu_4"
)
stopifnot(all(focus_sigs %in% names(all_sigs)))

print(sapply(all_sigs[focus_sigs], length))   # genes per signature

# 5. Save 
saveRDS(all_sigs[focus_sigs], "data/focus_sigs.rds")