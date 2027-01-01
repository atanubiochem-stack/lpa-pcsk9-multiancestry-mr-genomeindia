# Data Availability & Attribution (Study 1 — v2.0.0)

All analyses use aggregate, non-identifiable summary statistics and public allele-frequency releases. Multi-gigabyte genome-wide archives, controlled-access raw Synapse bundles, and third-party files whose licenses prohibit redistribution are excluded from this repository; exact accessions and scripts to regenerate the compact files are listed below.

| Dataset | Role | Accession / Source | Notes & Redistribution Status |
| :--- | :--- | :--- | :--- |
| **Lp(a) (EUR)** | Arm 1A Exposure | GWAS Catalog `GCST90468081` (UKB field `30790`, *N* = 394,642) | Cis-window included (`data/gwas/`) |
| **PCSK9 pQTL (EUR)** | Arm 1A Comparator Exposure | UKB-PPP Synapse `syn51364943` / `syn51468818` (*N* = 34,090 protein-specific QC subset of 34,557 cohort) | Cis-window included; raw Synapse requires free registration |
| **Coronary Artery Disease** | Arm 1A Outcome | GWAS Catalog `GCST90132314` (Aragam et al. 2022; 181,522 cases / 984,168 controls) | Cis-window included |
| **Ischaemic Stroke (EUR)** | Arm 1A Outcome | GWAS Catalog `GCST90104540` (GIGASTROKE; 62,100 cases / 1,234,808 controls) | Cis-window included |
| **Type 2 Diabetes (EUR)** | Arm 1A Safety Outcome | FinnGen `finngen_R10_T2D` (65,085 cases / 335,112 controls) | Public GCS bucket; zero UKB overlap; cis-window included |
| **LDL Cholesterol (EUR)** | Arm 1A Positive Control | GWAS Catalog `GCST90239658` (GLGC 2021; *N* = 1,320,016) | Cis-window included |
| **Pan-UKBB South Asian (`CSA`)** | Arm 1B Exposure & Outcomes | `s3://pan-ukb-us-east-1` (`30790`, `30780`, `411.4`, `I63`, `250.2`) | Cis-windows included (`data/pan_ukbb/`) |
| **PCSK9 pQTL (`CSA`)** | Arm 1B Comparator Exposure | UKB-PPP Synapse `syn51516472` (*N* = 899) | Cis-window included |
| **GLGC 2021 SAS LDL-C (no-UKB)** | Arm 1B Positive Control (v2) | GLGC 2021 South Asian excl. UKB (Graham et al., *Nature* 2021) | Cis-window included (`data/study1_upgrade/`) |
| **GIGASTROKE SAS AIS & LAS** | Arm 1B Stroke Upgrade (v2) | Mishra et al., *Nature* 2022 (SAS AIS & large-artery stroke) | Cis-windows included (`data/study1_upgrade/`) |
| **T2DGGI SAS T2D** | Arm 1B T2D Safety Replication (v2) | Suzuki et al., *Nature* 2024 (`10.1038/s41586-024-07019-6`; DIAGRAM Consortium) | **Raw zip excluded per DIAGRAM terms**; compact MR results in `results/presubmission_audit/s1_s2_s3_t2dggi_diamante_sas_mr.tsv` |
| **DIAMANTE SAS T2D** | Arm 1B T2D Safety Replication (v2) | Mahajan et al., *Nat Genet* 2022 (`10.1038/s41588-022-01058-3`; DIAGRAM Consortium) | **Raw zip excluded per DIAGRAM terms**; compact MR results in `results/presubmission_audit/s1_s2_s3_t2dggi_diamante_sas_mr.tsv` |
| **British South Asian Knockouts** | Arm 2 Knockout Benchmark (v2) | Kim et al., *Nat Genet* 2026 (`10.1038/s41588-026-02546-6`; 44,028 G&H exomes) | Raw `MOESM4_ESM.xlsx` excluded; compact 18-gene summaries in `results/presubmission_audit/kim2026_st16_18genes.tsv` & `kim2026_st14_18genes.tsv` |
| **1000 Genomes Phase 3 LD** | Arm 1A/1B, SuSiE & cML | `http://fileserve.mrcieu.ac.uk/ld/1kg.v3.tgz` | Excluded (~8 GB); place in `data/ld_ref/` |
| **GenomeIndia Overall & 83-Group AF** | Arm 2 / 2B Audit | IBDC GenomeIndia (`9768GI_SummaryStats`, `MAF_83populations.tsv`, *N* = 9,768 WGS) | Excluded (~31 GB); download from [IBDC Portal](https://ibdc.dbt.gov.in/genomeindia/loadindex) |
| **gnomAD v4** | Arm 2 NFE & SAS Benchmark | `gnomad_r4` GraphQL API | Queried subset included (`data/gnomad/`) |
| **Ensembl VEP + LOFTEE** | Arm 2 / KIV-2 QC | Ensembl REST API (`LoF=loftee`; `ENST00000302118`, `ENST00000316300`) | Cached JSONs for 24 `LPA` pLoFs included |
