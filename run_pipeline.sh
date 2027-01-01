#!/usr/bin/env bash
set -euo pipefail

# Primary Arm 1 & Arm 2 pipeline (v1)
python preprocess_gwas_loci.py
Rscript arm1_lpa_pcsk9_drug_target_mr.R
Rscript arm1b_sas_replication_mr.R
python arm2_genomeindia_translational_audit.py
python arm2b_genomeindia_83subpop_audit.py

# v2.0.0 Post-review multi-signal, KIV-2 & external replication extensions
Rscript scripts/run_presubmission_mr_and_susie.R
Rscript scripts/run_cismr_cml_sensitivity.R
python scripts/run_presubmission_genomeindia_audit.py

# Optional: re-run T2DGGI/DIAMANTE extraction after placing licensed DIAGRAM zips in data/ext_t2dggi/
# python scripts/extensions/extract_t2dggi_diamante.py
# python scripts/extensions/run_t2dggi_diamante_all3.py
# python scripts/extensions/audit_t2dggi_hits.py
