library(GEOquery)
library(SummarizedExperiment)
setwd("A:/advancedproject")
source("functions.R")

eptb_raw <- getGEO(filename = "data/GSE83456_series_matrix.txt.gz", getGPL = FALSE)
eptb_raw