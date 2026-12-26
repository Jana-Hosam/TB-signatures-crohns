# =============================================================
# 06_load_IBD_adult.R
# Purpose: load adult IBD data (GSE94648; Affymetrix arrays processed
#          with a Brainarray Entrez CDF, so rows are Entrez IDs)
#          and map Entrez IDs to gene symbols
# Input:   data/GSE94648_series_matrix.txt.gz, data/tb_clean.rds,
#          data/sig_dirs.rds, data/alias_map_tb.rds
# Output:  data/ibd_clean.rds, data/alias_map_ibd.rds
# =============================================================

library(GEOquery)
library(SummarizedExperiment)
source("functions.R")

ibd      <- getGEO(filename = "data/GSE94648_series_matrix.txt.gz", getGPL = FALSE)
ibd_info <- colData(ibd)

# 1. Map Entrez IDs (e.g. "10000_at") to symbols
# Uses the Entrez-to-symbol table from the GSE42834 annotation, so
# both datasets share the same gene names
tb_clean <- readRDS("data/tb_clean.rds")
ann <- as.data.frame(rowData(tb_clean))[, c("Entrez_Gene_ID", "Symbol")]
ann <- unique(ann[!is.na(ann$Entrez_Gene_ID) & ann$Entrez_Gene_ID != "", ])

ibd_entrez <- sub("_at$", "", rownames(ibd))
ibd_symbol <- ann$Symbol[match(ibd_entrez, as.character(ann$Entrez_Gene_ID))]
keep <- !is.na(ibd_symbol)

# 2. Average rows that map to the same symbol
sums     <- rowsum(assay(ibd)[keep, ], group = ibd_symbol[keep])
n_rows   <- as.vector(table(ibd_symbol[keep])[rownames(sums)])
ibd_expr <- sums / n_rows
stopifnot(nrow(ibd_expr) == 17747)

# 3. Gene name aliases for this dataset
# Two signature genes appear under older names here
alias_map_tb  <- readRDS("data/alias_map_tb.rds")
alias_map_ibd <- c(alias_map_tb, CXCR5 = "BLR1", SDR39U1 = "C14orf124")
saveRDS(alias_map_ibd, "data/alias_map_ibd.rds")

# FCGR1A, FCGR1B, FCGR1C, IFITM3 and LOC728744 are absent:
# their Entrez IDs were filtered out of this dataset
sig_dirs <- readRDS("data/sig_dirs.rds")
needed   <- unique(unlist(sig_dirs))
print(setdiff(needed, genes_available(needed, alias_map_ibd, ibd_expr)))

# 4. Sample groups: disease and endoscopic activity
phen <- ibd_info$case_phenotype.ch1
act  <- ibd_info$endoscopic_activity.ch1
group_ibd <- ifelse(phen == "Control", "Healthy",
                    paste(ifelse(phen == "Crohn", "Crohns", "UC"), act, sep = "_"))
print(table(group_ibd))

# 5. Save as a SummarizedExperiment
ibd_col <- ibd_info
ibd_col$group <- group_ibd
ibd_clean <- SummarizedExperiment(assays = list(expr = ibd_expr), colData = ibd_col)
saveRDS(ibd_clean, "data/ibd_clean.rds")