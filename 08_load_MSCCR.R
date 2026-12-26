library(GEOquery)
library(SummarizedExperiment)
setwd("A:/advancedproject")
source("functions.R")

# ---- 1. Sample information ----
msccr      <- getGEO(filename = "data/GSE186507_series_matrix.txt.gz", getGPL = FALSE)
msccr_info <- colData(msccr)
table(msccr_info$ibd_disease.ch1, useNA = "ifany")
table(msccr_info$ibd_endoseverity_4levels.ch1, msccr_info$ibd_disease.ch1, useNA = "ifany")

# ---- 2. Raw counts ----
msccr_counts <- as.matrix(read.table("data/GSE186507_MSCCR_Blood_counts.txt.gz",
                                     header = TRUE, check.names = FALSE))
dim(msccr_counts)
msccr_counts[1:3, 1:3]
first_lines <- readLines(gzfile("data/GSE186507_MSCCR_Blood_counts.txt.gz"), n = 3)
substr(first_lines, 1, 200)

msccr_info$sample_id <- sub(",.*", "", msccr_info$title)
head(msccr_info$sample_id)
all(colnames(msccr_counts) %in% msccr_info$sample_id)

msccr_counts <- msccr_counts[rowSums(msccr_counts) > 0, ]
dim(msccr_counts)

BiocManager::install("org.Hs.eg.db")
library(org.Hs.eg.db)
lib_full <- colSums(msccr_counts)
msccr_symbol <- mapIds(org.Hs.eg.db,
                       keys     = rownames(msccr_counts),
                       keytype  = "ENSEMBL",
                       column   = "SYMBOL",
                       multiVals = "first")
sum(!is.na(msccr_symbol))
keep <- !is.na(msccr_symbol)
counts_sym <- rowsum(msccr_counts[keep, ], group = msccr_symbol[keep])
dim(counts_sym)

msccr_expr <- log2_cpm(counts_sym, lib_size = lib_full)
summary(as.vector(msccr_expr[1:2000, ]))

sig_dirs <- readRDS("data/sig_dirs.rds")
needed   <- unique(unlist(sig_dirs))
setdiff(needed, rownames(msccr_expr))
c("FCGR1BP", "GASK1B", "FCGR1CP", "WARS1") %in% rownames(msccr_expr)
grep("SCO2|FCGR1", rownames(msccr_expr), value = TRUE)

old_ids <- c(SCO2 = "ENSG00000130489", FCGR1B = "ENSG00000198019", FCGR1C = "ENSG00000265531")
old_ids %in% rownames(msccr_counts)

extra <- log2_cpm(msccr_counts[old_ids[c("SCO2", "FCGR1B")], , drop = FALSE],
                  lib_size = lib_full)
rownames(extra) <- c("SCO2", "FCGR1B")
msccr_expr <- rbind(msccr_expr, extra)
dim(msccr_expr)
alias_map_msccr <- c(FAM198B = "GASK1B", WARS = "WARS1")
setdiff(needed, genes_available(needed, alias_map_msccr, msccr_expr))
saveRDS(alias_map_msccr, "data/alias_map_msccr.rds")

idx <- match(colnames(msccr_expr), msccr_info$sample_id)
mi  <- msccr_info[idx, ]

disease <- mi$ibd_disease.ch1
sev     <- mi$ibd_endoseverity_4levels.ch1
group_msccr <- ifelse(disease == "Control", "Healthy", paste(disease, sev, sep = "_"))
group_msccr[grepl("_NA$", group_msccr)] <- NA
table(group_msccr, useNA = "ifany")

mi$group  <- group_msccr
mi$sescd  <- as.numeric(mi$ibdsescd_totalsescd.ch1)
mi$crp    <- as.numeric(mi$crp_jjmgl_log2.ch1)
mi$calpro <- as.numeric(mi$log2_fecalcalpro_mgperg.ch1)

table(group_msccr, useNA = "ifany")

rownames(mi) <- colnames(msccr_expr)
msccr_clean <- SummarizedExperiment(assays = list(log2cpm = msccr_expr), colData = mi)
saveRDS(msccr_clean, "data/msccr_clean.rds")
dim(msccr_clean)
