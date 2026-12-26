# =============================================================
# 08_load_MSCCR.R
# Purpose: load adult IBD blood RNA-seq with endoscopic severity
#          (GSE186507, Mount Sinai Crohn's and Colitis Registry)
# Input:   data/GSE186507_series_matrix.txt.gz,
#          data/GSE186507_MSCCR_Blood_counts.txt.gz, data/sig_dirs.rds
# Output:  data/msccr_clean.rds, data/alias_map_msccr.rds
# =============================================================

library(GEOquery)
library(SummarizedExperiment)
library(org.Hs.eg.db)
source("functions.R")

# 1. Sample information
msccr_info <- colData(getGEO(filename = "data/GSE186507_series_matrix.txt.gz", getGPL = FALSE))
msccr_info$sample_id <- sub(",.*", "", msccr_info$title)

# 2. Raw counts (rows = Ensembl IDs)
msccr_counts <- as.matrix(read.table("data/GSE186507_MSCCR_Blood_counts.txt.gz",
                                     header = TRUE, check.names = FALSE))
stopifnot(all(colnames(msccr_counts) %in% msccr_info$sample_id))
msccr_counts <- msccr_counts[rowSums(msccr_counts) > 0, ]   # drop genes with no reads

# Library size from all genes, before any are lost in symbol mapping
lib_full <- colSums(msccr_counts)

# 3. Map Ensembl IDs to symbols, sum duplicates, log2 CPM
msccr_symbol <- mapIds(org.Hs.eg.db,
                       keys      = rownames(msccr_counts),
                       keytype   = "ENSEMBL",
                       column    = "SYMBOL",
                       multiVals = "first")
keep       <- !is.na(msccr_symbol)
counts_sym <- rowsum(msccr_counts[keep, ], group = msccr_symbol[keep])
msccr_expr <- log2_cpm(counts_sym, lib_size = lib_full)

# 4. Add two signature genes whose old Ensembl IDs are not mapped by org.Hs.eg.db
old_ids <- c(SCO2 = "ENSG00000130489", FCGR1B = "ENSG00000198019")
extra <- log2_cpm(msccr_counts[old_ids, , drop = FALSE], lib_size = lib_full)
rownames(extra) <- names(old_ids)
msccr_expr <- rbind(msccr_expr, extra)
stopifnot(nrow(msccr_expr) == 32959)

# 5. Gene name aliases (newer official symbols in this dataset)
alias_map_msccr <- c(FAM198B = "GASK1B", WARS = "WARS1")
saveRDS(alias_map_msccr, "data/alias_map_msccr.rds")

sig_dirs <- readRDS("data/sig_dirs.rds")
needed   <- unique(unlist(sig_dirs))
print(setdiff(needed, genes_available(needed, alias_map_msccr, msccr_expr)))  # expect FCGR1C, LOC728744

# 6. Groups: disease and endoscopic severity (4 levels)
# Controls are non-IBD patients who had an endoscopy, labelled "Healthy" here
idx <- match(colnames(msccr_expr), msccr_info$sample_id)
mi  <- msccr_info[idx, ]

disease     <- mi$ibd_disease.ch1
sev         <- mi$ibd_endoseverity_4levels.ch1
group_msccr <- ifelse(disease == "Control", "Healthy", paste(disease, sev, sep = "_"))
group_msccr[grepl("_NA$", group_msccr)] <- NA   # 2 patients with no severity score
print(table(group_msccr, useNA = "ifany"))

# Clinical measures kept for later analyses
mi$group  <- group_msccr
mi$sescd  <- as.numeric(mi$ibdsescd_totalsescd.ch1)
mi$crp    <- as.numeric(mi$crp_jjmgl_log2.ch1)
mi$calpro <- as.numeric(mi$log2_fecalcalpro_mgperg.ch1)

# 7. Save as a SummarizedExperiment
rownames(mi) <- colnames(msccr_expr)
msccr_clean <- SummarizedExperiment(assays = list(log2cpm = msccr_expr), colData = mi)
saveRDS(msccr_clean, "data/msccr_clean.rds")