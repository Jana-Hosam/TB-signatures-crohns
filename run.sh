#!/usr/bin/env bash
set -e
cd "$(dirname "$0")"
mkdir -p results

Rscript tests.R

for s in 01_signatures.R 02_load_TB_data.R 03_score_TB.R 04_load_Crohn_data.R 05_score_both.R 06_load_IBD_adult.R 07_score_IBD_adult.R 08_load_MSCCR.R 09_score_MSCCR.R 10_score_RoeOD4.R 11_load_EPTB.R 12_pca_qc.R; do
  echo "=== Running $s"
  Rscript "$s"
done

echo "Pipeline finished. Results are in results/"