library(GEOquery)
library(SummarizedExperiment)
setwd("A:/advancedproject")
source("functions.R")

ibd <- getGEO(filename = "data/GSE94648_series_matrix.txt.gz", getGPL = FALSE)
dim(ibd)
ibd_info <- colData(ibd)
colnames(ibd_info)


head(rownames(ibd), 10)
unique(ibd_info$data_processing)
table(ibd_info$case_phenotype.ch1, ibd_info$endoscopic_activity.ch1, useNA = "ifany")
table(ibd_info$tissue.ch1)
table(ibd_info$treatment.ch1, useNA = "ifany")
tb_clean <- readRDS("data/tb_clean.rds")
ann <- as.data.frame(rowData(tb_clean))[, c("Entrez_Gene_ID", "Symbol")]
ann <- unique(ann[!is.na(ann$Entrez_Gene_ID) & ann$Entrez_Gene_ID != "", ])
ibd_entrez <- sub("_at$", "", rownames(ibd))
ibd_symbol <- ann$Symbol[match(ibd_entrez, as.character(ann$Entrez_Gene_ID))]
sum(!is.na(ibd_symbol))

keep <- !is.na(ibd_symbol)
sum(duplicated(ibd_symbol[keep]))

sym_kept  <- ibd_symbol[keep]
sums      <- rowsum(assay(ibd)[keep, ], group = sym_kept)
n_rows    <- as.vector(table(sym_kept)[rownames(sums)])
ibd_expr  <- sums / n_rows
dim(ibd_expr)
summary(as.vector(ibd_expr))

sig_dirs     <- readRDS("data/sig_dirs.rds")
alias_map_tb <- readRDS("data/alias_map_tb.rds")
needed <- unique(unlist(sig_dirs))
setdiff(needed, genes_available(needed, alias_map_tb, ibd_expr))

check_ids <- c(FCGR1A = "2209", FCGR1B = "2210", IFITM3 = "10410",
               CXCR5 = "643", SDR39U1 = "56948")
paste0(check_ids, "_at") %in% rownames(ibd)
ann[ann$Symbol %in% names(check_ids), ]

ibd_symbol[ibd_entrez %in% c("643", "56948")]

alias_map_ibd <- c(alias_map_tb, CXCR5 = "BLR1", SDR39U1 = "C14orf124")
setdiff(needed, genes_available(needed, alias_map_ibd, ibd_expr))
saveRDS(alias_map_ibd, "data/alias_map_ibd.rds")

phen <- ibd_info$case_phenotype.ch1
act  <- ibd_info$endoscopic_activity.ch1

group_ibd <- ifelse(phen == "Control", "Healthy",
                    paste(ifelse(phen == "Crohn", "Crohns", "UC"), act, sep = "_"))
table(group_ibd)
ibd_col <- ibd_info
ibd_col$group <- group_ibd
ibd_clean <- SummarizedExperiment(assays = list(expr = ibd_expr), colData = ibd_col)
dim(ibd_clean)
saveRDS(ibd_clean, "data/ibd_clean.rds")
