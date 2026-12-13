# Data Availability & Attribution

All analyses use aggregate, non-identifiable summary statistics and public allele-frequency releases. Multi-gigabyte genome-wide archives and controlled-access raw Synapse bundles are excluded from this repository; exact accessions and scripts to regenerate the compact `data/` cis-window files are documented below.

| Dataset | Role | Accession / Source | Notes & Access Terms |
| :--- | :--- | :--- | :--- |
| **Lp(a) (EUR)** | Arm 1A Exposure | GWAS Catalog `GCST90468081` (UKB field `30790`, $N = 394,642$) | Harmonised `.h.tsv.gz` fetched via `scripts/fetch_cis_gwas.py` |
| **PCSK9 pQTL (EUR)** | Arm 1A Comparator Exposure | UKB-PPP Synapse `syn51364943` / `syn51468818` ($N = 34,090$ EUR discovery) | Controlled-access registration at Synapse (`CC BY`); cis-window extracted via `preprocess_gwas_loci.py` |
| **Coronary Artery Disease** | Arm 1A Outcome | GWAS Catalog `GCST90132314` (Aragam et al. 2022; $181,522$ cases / $984,168$ controls) | Harmonised GRCh38 via `scripts/fetch_cis_gwas.py` |
| **Ischaemic Stroke** | Arm 1A Outcome | GWAS Catalog `GCST90104540` (GIGASTROKE; $62,100$ cases / $1,234,808$ controls) | Harmonised GRCh38 via `scripts/fetch_cis_gwas.py` |
| **Type 2 Diabetes** | Arm 1A Safety Outcome | FinnGen `finngen_R10_T2D` ($65,085$ cases / $335,112$ controls) | Public GCS bucket (`finngen-public-data-r10`), zero UKB overlap |
| **LDL Cholesterol** | Arm 1A Positive Control | GWAS Catalog `GCST90239658` (GLGC 2021; $N = 1,320,016$) | Harmonised GRCh38 via `scripts/fetch_cis_gwas.py` |
| **Pan-UKBB South Asian (`CSA`)** | Arm 1B Exposure & Outcomes | `s3://pan-ukb-us-east-1` (`biomarkers-30790`, `30780`, `phecode-411.4`, `icd10-I63`, `phecode-250.2`) | Extracted & lifted GRCh37→GRCh38 via `scripts/fetch_pan_ukbb_sas.py` |
| **PCSK9 pQTL (CSA)** | Arm 1B Comparator Exposure | UKB-PPP Synapse `syn51516472` ($N = 899$) | Central/South Asian subset; preprocessed via `preprocess_gwas_loci.py` |
| **1000 Genomes Phase 3 LD** | Arm 1A (`EUR`) & 1B (`SAS`) | `http://fileserve.mrcieu.ac.uk/ld/1kg.v3.tgz` | Excluded due to size (~8 GB unpacked); place in `data/ld_ref/` |
| **GenomeIndia Overall AF** | Arm 2 Audit | IBDC GenomeIndia `9768GI_SummaryStats` ($N = 9,768$ WGS, GRCh38) | Excluded due to size (~4 GB); download from [IBDC Portal](https://ibdc.dbt.gov.in/genomeindia/loadindex) |
| **GenomeIndia 83-Group AF** | Arm 2B Deconvolution | `MAF_83populations.tsv` ($83$ Indian subpopulations) | Excluded due to size (`27.1 GB`); extracted matrix & summary tables included in `results/arm2_genomeindia/subpop_83/` |
| **gnomAD v4** | Arm 2 NFE & SAS Benchmark | `gnomad_r4` GraphQL API (`https://gnomad.broadinstitute.org/policies`) | Queried for target variants in `data/gnomad/gnomad_v4_lpa_pcsk9_grch38.tsv.gz` |
| **Ensembl VEP + LOFTEE** | Arm 2 / 2B pLoF Annotation | Ensembl REST API (`https://useast.ensembl.org/index.html`, `LoF=loftee`) | MANE Select transcripts `ENST00000302118` (`PCSK9`) & `ENST00000316300` (`LPA`) |
