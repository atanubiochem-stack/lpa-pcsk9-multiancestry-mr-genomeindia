# Multi-Ancestry Drug-Target Mendelian Randomisation and 83-Subpopulation GenomeIndia Translational Audit of *LPA* and *PCSK9* Inhibition

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

Reproducible bioinformatics and statistical pipeline accompanying the manuscript:

> Mondal S, Dutta AK. *Multi-Ancestry Drug-Target Mendelian Randomisation and 83-Subpopulation GenomeIndia Translational Audit of LPA and PCSK9 Inhibition*. Department of Biochemistry, All India Institute of Medical Sciences (AIIMS) Kalyani, West Bengal, India (2026).

---

## Study Overview

This repository contains the R and Python pipelines, preprocessed GRCh38 *cis*-window inputs, and derived summary tables/figures to:
1. **Extract and standardise** *cis*-regulatory windows around *LPA* (`chr6`) and *PCSK9* (`chr1`) on GRCh38 from multi-ancestry GWAS and pQTL summary statistics (`preprocess_gwas_loci.py`, `scripts/fetch_cis_gwas.py`, `scripts/fetch_pan_ukbb_sas.py`).
2. **Execute Arm 1A (EUR Discovery)** drug-target Mendelian randomisation (`TwoSampleMR`, `MendelianRandomization` at $r^2 < 0.001$ and LD-adjusted $r^2 < 0.10$ across `±200 kb` *cis*-windows), Steiger directionality filtering, Bayesian colocalisation (`coloc.abf`), and zero-overlap FinnGen R10 T2D safety testing (`arm1_lpa_pcsk9_drug_target_mr.R`).
3. **Execute Arm 1B (SAS Replication)** using Pan-UK Biobank CSA/SAS (`30790`, `411.4`, `I63`, `250.2`, `30780`), UKB-PPP CSA *PCSK9* (`syn51516472`), and 1000G `SAS` LD with cross-ancestry Cochran's Q heterogeneity testing (`arm1b_sas_replication_mr.R`).
4. **Execute Arm 2A** pan-Indian transferability (`ΔEAF`, Hudson's $F_{ST}$, projected $R^2$ ratio) and Ensembl VEP + LOFTEE high-confidence pLoF carrier auditing across `9,768` whole genomes from GenomeIndia and gnomAD v4 (`arm2_genomeindia_translational_audit.py`, `scripts/annotate_genomeindia_vep.py`), rendering Figure 4.
5. **Execute Arm 2B** 83-subpopulation GenomeIndia deconvolution across linguistic groups and Wahlund-corrected expected homozygosity ($\sum w_i q_i^2$) modelling (`arm2b_genomeindia_83subpop_audit.py`), rendering Figure 5.

---

## Repository Structure

```text
.
├── preprocess_gwas_loci.py                    # Streaming cis-locus standardiser (GWAS Catalog, UKB-PPP, FinnGen, Pan-UKBB)
├── arm1_lpa_pcsk9_drug_target_mr.R            # Arm 1A EUR drug-target MR + coloc
├── arm1b_sas_replication_mr.R                 # Arm 1B SAS replication + EUR-vs-SAS concordance
├── arm2_genomeindia_translational_audit.py    # Arm 2A Pan-Indian GenomeIndia & pLoF audit + Figure 4
├── arm2b_genomeindia_83subpop_audit.py        # Arm 2B 83-subpopulation deconvolution, Wahlund audit + Figure 5
├── run_pipeline.sh                            # End-to-end execution commands
├── scripts/
│   ├── fetch_cis_gwas.py                      # Tabix HTTP-range extractor (GWAS Catalog & FinnGen)
│   ├── fetch_pan_ukbb_sas.py                  # Tabix extractor + hg19->hg38 liftover (Pan-UKBB CSA)
│   └── annotate_genomeindia_vep.py            # Ensembl REST VEP + LOFTEE HC annotator
├── data/
│   ├── gwas/                                  # Preprocessed GRCh38 cis-window .tsv.gz inputs (Arm 1A)
│   ├── pan_ukbb/                              # Preprocessed GRCh38 cis-window .tsv.gz inputs (Arm 1B)
│   ├── gnomad/                                # gnomAD v4 NFE/SAS reference AFs for target variants
│   └── genomeindia/                           # VEP+LOFTEE annotated exonic/splice variants
├── results/                                   # All summary tables and 300 DPI publication figures
├── DATA_AVAILABILITY.md
├── CITATION.cff
├── .zenodo.json
├── LICENSE                                    # MIT License
├── requirements.txt
└── install_r_packages.R
```

---

## Software Requirements
- **Python 3.9+** (tested on `3.11`): `pandas`, `numpy`, `matplotlib`, `pyliftover`, `synapseclient` (`pip install -r requirements.txt`)
- **R 4.3+** (tested on `4.6.1`): `TwoSampleMR`, `MendelianRandomization`, `coloc`, `ieugwasr`, `data.table`, `dplyr`, `purrr`, `tibble`, `ggplot2`, `R.utils`, `genetics.binaRies` (`Rscript install_r_packages.R`)
- **PLINK 1.9** (bundled via `genetics.binaRies` for *cis*-instrument LD clumping at $r^2 < 0.001$ and LD matrices at $r^2 < 0.10$)

---

## Public Data Sources (GRCh38)
All analyses use publicly available summary-level datasets (no individual-level participant data):
- **Plasma Lp(a):** UK Biobank via NHGRI-EBI GWAS Catalog (`GCST90468081`, $N = 394,642$)
- **Circulating PCSK9:** UKB-PPP via Synapse (`syn51364943` / `syn51468818` EUR discovery $N = 34,090$; `syn51516472` CSA $N = 899$; full project $N = 54,219$)
- **LDL-C (Positive Control):** GLGC 2021 (`GCST90239658`)
- **Coronary Artery Disease:** Aragam et al. (`GCST90132314`)
- **Ischaemic Stroke:** GIGASTROKE (`GCST90104540`)
- **Type 2 Diabetes (Zero-Overlap Safety):** FinnGen Release 10 (`finngen_R10_T2D`)
- **South Asian Replication:** Pan-UK Biobank CSA/SAS GWAS (`30790`, `411.4`, `I63`, `250.2`, `30780`, lifted GRCh37→GRCh38)
- **Indian Whole-Genome Reference:** GenomeIndia (`9768GI_SummaryStats` and `MAF_83populations`, $9,768$ WGS across $83$ subpopulations, IBDC) and gnomAD v4 (`NFE` & `SAS`)

See `DATA_AVAILABILITY.md` for full access instructions and consortium terms.

---

## Quick Start

See `run_pipeline.sh` for the step-by-step execution commands across Arms 1A, 1B, 2A, and 2B.

## Ethics & License
- **Ethics:** Secondary analysis of anonymized, publicly available summary-level genomic data with an Institutional Ethics Committee (IEC) waiver from AIIMS Kalyani (ICMR National Ethical Guidelines 2017).
- **License:** Released under the [MIT License](LICENSE).

## Contact
**Dr. Atanu Kumar Dutta, MD** (Corresponding Author & Principal Investigator)  
Additional Professor, Department of Biochemistry, AIIMS Kalyani, West Bengal, India  
Email: `atanu.biochem@aiimskalyani.edu.in` | ORCID: [0000-0002-8413-3454](https://orcid.org/0000-0002-8413-3454)

See `CITATION.cff` and `.zenodo.json` for formal citation metadata.
