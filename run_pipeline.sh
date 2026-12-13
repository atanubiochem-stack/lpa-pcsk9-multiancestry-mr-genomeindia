#!/usr/bin/env bash
set -euo pipefail

# 1. Inspect cis-window preprocessing CLI
python3 preprocess_gwas_loci.py --help

# 2. Run Arm 1A (European discovery drug-target MR & Bayesian colocalisation)
# Requires 1000G EUR LD reference in data/ld_ref/EUR
Rscript arm1_lpa_pcsk9_drug_target_mr.R

# 3. Run Arm 1B (South Asian Pan-UKBB CSA replication & EUR-vs-SAS concordance)
# Requires 1000G SAS LD reference in data/ld_ref/SAS
Rscript arm1b_sas_replication_mr.R

# 4. Run Arm 2A (Pan-Indian GenomeIndia transferability, pLoF burden & Figure 4)
# Requires GenomeIndia 9768GI_SummaryStats/
python3 arm2_genomeindia_translational_audit.py

# 5. Run Arm 2B (83-subpopulation deconvolution, Wahlund homozygosity & Figure 5)
# Requires MAF_83populations/MAF_83populations.tsv
python3 arm2b_genomeindia_83subpop_audit.py --subpop-wide-tsv MAF_83populations/MAF_83populations.tsv
