# Do Blood Transcriptomic Signatures of Tuberculosis Misclassify Crohn's Disease as Active Tuberculosis?

CBIO311 Advanced Programming and Data, Capstone Project (Track E: Processed omics and disease pathways), Nile University.
Author: Jana Hosam Abd El Wahab

## Question

Crohn's disease (CD) and intestinal tuberculosis (TB) are often confused in TB-endemic countries. Blood transcriptomic signatures can detect active TB, but many of their genes are inflammatory and are also active in CD. This project tests whether published TB blood signatures give false-positive TB results in CD patients.

- **H1:** CD patients score higher than healthy controls, and specificity against CD falls as CD activity and severity increase.
- **H2:** Signatures built against other diseases ("OD" signatures) are less affected by CD.
- **H3:** Signatures score lower in extrapulmonary than pulmonary TB, so a cut-off tuned to extrapulmonary TB loses further specificity against CD.

## Main results

- All 9 direction-aware signatures detect pulmonary TB well: AUC 0.98 to 1.00 vs healthy in GSE42834, and 0.96 to 0.99 in the independent cohort GSE83456.
- CD patients score above healthy controls: AUC 0.65 to 0.88 in paediatric CD (GSE112057).
- At a cut-off giving 90% pulmonary TB sensitivity, specificity against CD falls with endoscopic severity (MSCCR). In severe CD, 4 of 9 signatures fall below the WHO 2025 minimal target of 80% specificity, and none reaches 95%.
- Extrapulmonary TB scores lower than pulmonary TB for every signature (AUC 0.29 to 0.41). With a cut-off tuned to extrapulmonary TB, specificity in severe CD drops to 19 to 55% (all bootstrap 95% CI upper bounds below 80%), and to 37 to 71% in active adult CD (GSE94648).

All results are computational and need prospective clinical validation.

## Data (not included in this repository)

Raw data are not uploaded. Download each file from NCBI GEO and place it in a folder named `data/` in the project root, without unzipping.

| Dataset | Role | File(s) to download | GEO page |
| --- | --- | --- | --- |
| GSE42834 | TB reference (pulmonary TB, sarcoidosis, pneumonia, lung cancer, healthy) | `GSE42834_series_matrix.txt.gz` | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE42834 |
| GSE83456 | Independent TB; pulmonary and extrapulmonary TB | `GSE83456_series_matrix.txt.gz` | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE83456 |
| GSE112057 | Paediatric CD, UC, JIA, healthy (RNA-seq) | `GSE112057_series_matrix.txt.gz`, `GSE112057_RawCounts_dataset.txt.gz` | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE112057 |
| GSE94648 | Adult CD and UC, active and inactive | `GSE94648_series_matrix.txt.gz` | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE94648 |
| GSE186507 | Adult IBD by endoscopic severity (MSCCR, RNA-seq) | `GSE186507_series_matrix.txt.gz`, `GSE186507_MSCCR_Blood_counts.txt.gz` | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE186507 |

Series matrix files are under "Series Matrix File(s)" on each GEO page; count files are under "Supplementary file". The Illumina platform annotation (`GPL10558.soft.gz`) is downloaded automatically by `02_load_TB_data.R`.

## How to run

Requirements: R 4.6.2 and a Linux or WSL shell. Raw GEO files must be placed in `data/` first (see Data above).

```bash
# 1. Install the exact package versions recorded in renv.lock
Rscript -e 'renv::restore()'

# 2. Run the tests and the whole pipeline
bash run.sh
```

Outputs are written to `results/`.

On Ubuntu, some R packages need system libraries first:

```bash
sudo apt install r-base-dev libcurl4-openssl-dev libssl-dev libxml2-dev \
  libfontconfig1-dev libharfbuzz-dev libfribidi-dev libfreetype-dev \
  libpng-dev libtiff-dev libjpeg-dev libmagick++-7.q16-5 cmake
```

**Tested on** Ubuntu 26.04 (WSL2) with R 4.6.2, starting from the raw GEO files only, and on Windows 11 (Git Bash). All result tables were identical on both systems. Full run log: `results/run_log_ubuntu.txt`.

## Scripts

| Script | What it does | Main output |
| --- | --- | --- |
| `functions.R` | Original functions: gene-name aliasing, direction-aware scoring, AUC and bootstrap CI, Hedges' g, log2 CPM, healthy-referenced z-scores | |
| `tests.R` | Five automated tests of the core functions | prints "All tests passed" |
| `01_signatures.R` | Signatures from TBSignatureProfiler plus four recent signatures curated from their papers | `focus_sigs.rds` |
| `02_load_TB_data.R` | Loads GSE42834, keeps whole blood, maps old gene symbols | `tb_clean.rds` |
| `03_score_TB.R` | Probe-to-gene averaging, direction-aware and ssGSEA scoring, TB validation | `tb_gene_expr.rds`, `sig_dirs.rds` |
| `04_load_Crohn_data.R` | Loads GSE112057 counts, fixes duplicated and Excel-corrupted symbols, log2 CPM | `cd_clean.rds` |
| `05_score_both.R` | AUC, effect sizes and gene-level comparison of TB vs paediatric CD | AUC, effect size and gene tables |
| `06_load_IBD_adult.R` | Loads GSE94648 and maps Entrez IDs to symbols | `ibd_clean.rds` |
| `07_score_IBD_adult.R` | AUC and WHO-aligned specificity in adult CD | `WHO_specificity_table.csv` |
| `08_load_MSCCR.R` | Loads GSE186507 counts, maps Ensembl IDs to symbols | `msccr_clean.rds` |
| `09_score_MSCCR.R` | Specificity by CD endoscopic severity | `fig_dose_response_specificity.png` |
| `10_score_RoeOD4.R` | Exploratory test of the Roe_OD_4 signature | `RoeOD4_exploratory.csv` |
| `11_load_EPTB.R` | Loads GSE83456; extrapulmonary TB cut-off analysis with bootstrap CIs | EPTB tables, `fig_eptb_cutoff_severe.png` |
| `12_pca_qc.R` | PCA quality control of MSCCR (top 2,000 variable genes; flags samples >3 SD) | `fig_pca_msccr.png` |

## Main tools

R 4.6.2 and Bioconductor 3.24: GEOquery, SummarizedExperiment, TBSignatureProfiler, org.Hs.eg.db. Package versions are fixed in `renv.lock`.

## AI-assistance disclosure

Claude (Anthropic) was used to discuss the project design, refine, and debug R code, and draft documentation. All code was typed and run by the author, and gene directions and reported values were checked against the original publications.

## License

Code is released under the MIT License (see `LICENSE`). Datasets belong to their original authors and are subject to GEO terms.
