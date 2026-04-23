#!/usr/bin/env bash
set -euo pipefail

# Placeholder PRS workflow. Replace the file names below with controlled
# analysis-environment paths.

THREADS="${THREADS:-8}"
DATA_DIR="${DATA_DIR:-data}"
RESULTS_DIR="${RESULTS_DIR:-results/prs}"
mkdir -p "${RESULTS_DIR}"

# Example GWAS command.
plink2 \
  --bfile "${DATA_DIR}/genotypes_qc" \
  --pheno "${DATA_DIR}/phenotypes.tsv" \
  --covar "${DATA_DIR}/covariates.tsv" \
  --glm hide-covar cols=+a1freq,+beta,+se,+p \
  --threads "${THREADS}" \
  --out "${RESULTS_DIR}/gwas_trait"

# Example PRSice2 command.
Rscript PRSice.R \
  --prsice PRSice_linux \
  --base "${RESULTS_DIR}/gwas_trait.glm.linear" \
  --target "${DATA_DIR}/genotypes_qc" \
  --pheno "${DATA_DIR}/phenotypes.tsv" \
  --cov "${DATA_DIR}/covariates.tsv" \
  --stat BETA \
  --beta \
  --binary-target F \
  --thread "${THREADS}" \
  --out "${RESULTS_DIR}/prs_scores"
