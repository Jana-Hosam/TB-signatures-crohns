library(GEOquery)
library(SummarizedExperiment)
setwd("A:/advancedproject")
source("functions.R")
counts_raw <- read.delim("data/GSE112057_RawCounts_dataset.txt.gz", check.names = FALSE)
dim(counts_raw)
counts_raw[1:5, 1:5]
sum(duplicated(counts_raw$Gene))
counts <- as.matrix(counts_raw[, -1])
rownames(counts) <- counts_raw$Gene
dim(counts)
counts[1:3, 1:3]

dup_genes <- unique(counts_raw$Gene[duplicated(counts_raw$Gene)])
length(dup_genes)
head(dup_genes, 40)

grep("-Sep|-Mar|-Dec", counts_raw$Gene, value = TRUE)
focus_sigs <- readRDS("data/focus_sigs.rds")
intersect(dup_genes, unlist(focus_sigs))

ambiguous <- counts_raw$Gene %in% dup_genes & grepl("-Mar|-Sep|-Dec", counts_raw$Gene)
sum(ambiguous)

keep_rows <- !ambiguous
counts <- rowsum(as.matrix(counts_raw[keep_rows, -1]), group = counts_raw$Gene[keep_rows])
dim(counts)
sum(duplicated(rownames(counts)))

sig_dirs <- readRDS("data/sig_dirs.rds")

all_needed <- unique(c(unlist(focus_sigs), unlist(sig_dirs)))
missing_cd <- setdiff(all_needed, rownames(counts))
missing_cd

sapply(c(missing_cd, "RAB5IF"), function(g) {
  paste(grep(g, rownames(counts), value = TRUE), collapse = ", ")
})

alias_map_cd <- c(
  SEPT1    = "1-Sep",
  C20orf24 = "C20orf24TGIF2C20orf24TGIF2",
  MCL1     = "MCL1ADAMTSL4AS1",
  NPC2     = "MIR4709NPC2",
  USP15    = "USP15MIR6125",
  DEFA3    = "DEFA1BDEFA1DEFA3"
)
# Not usable: SCO2 (merged with TYMP, a different protein-coding gene),
# HLA-F, LOC728744, LINC00402 (not in the count table)
saveRDS(alias_map_cd, "data/alias_map_cd.rds")

cd_meta <- getGEO(filename = "data/GSE112057_series_matrix.txt.gz", getGPL = FALSE)
cd_info <- colData(cd_meta)
dim(cd_info)
colnames(cd_info)

table(cd_info$disease.state..diagnosis..ch1, useNA = "ifany")
table(cd_info$tissue.ch1, useNA = "ifany")
head(cd_info$title)

cd_info$sample_id <- sub("_.*", "", cd_info$title)
head(cd_info$sample_id)
all(colnames(counts) %in% cd_info$sample_id)
group_map_cd <- c(
  "Control"            = "Healthy",
  "Crohn's Disease"    = "Crohns",
  "Ulcerative Colitis" = "UC",
  "Oligoarticular JIA" = "JIA_oligo",
  "Polyarticular JIA"  = "JIA_poly",
  "Systemic JIA"       = "JIA_systemic"
)
idx <- match(colnames(counts), cd_info$sample_id)
group_cd <- unname(group_map_cd[cd_info$disease.state..diagnosis..ch1[idx]])
table(group_cd, useNA = "ifany")

summary(colSums(counts))
cd_expr <- log2_cpm(counts)
summary(as.vector(cd_expr))

cd_col <- cd_info[idx, ]
rownames(cd_col) <- colnames(cd_expr)
cd_col$group <- group_cd

cd_clean <- SummarizedExperiment(assays = list(log2cpm = cd_expr), colData = cd_col)
dim(cd_clean)
saveRDS(cd_clean, "data/cd_clean.rds")
