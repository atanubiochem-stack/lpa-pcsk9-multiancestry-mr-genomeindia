# Multi-Ancestry Drug-Target Mendelian Randomisation of *LPA* and *PCSK9* Inhibition and Population-Stratified Genomic Transferability Across 9,768 Indian Genomes

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Zenodo DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.25157959-blue)](https://doi.org/10.5281/zenodo.25157959)

Reproducible R and Python pipeline (**v2.0.0 — updated 2027-01-01 post-Deep Review**) accompanying the manuscript (*European Journal of Preventive Cardiology*, EJPC):

> Mondal S, Dutta AK. *Multi-Ancestry Drug-Target Mendelian Randomisation of LPA and PCSK9 Inhibition and Population-Stratified Genomic Transferability Across 9,768 Indian Genomes*. Department of Biochemistry, All India Institute of Medical Sciences (AIIMS) Kalyani, West Bengal, India (2026–2027).

---

## What's New in v2.0.0

- **Multi-signal colocalisation & diagnostics:** `coloc.susie` across `p12` priors (`10⁻⁶`, `10⁻⁵`, `10⁻⁴`) with `kriging_rss`/`estimate_s_rss` LD-mismatch auditing (`scripts/run_presubmission_mr_and_susie.R`) and `cisMR-cML-DP` (`scripts/run_cismr_cml_sensitivity.R`).
- **Expanded South Asian replication (zero/low UKB overlap):** `GLGC 2021` SAS LDL-C (no-UKB) and `GIGASTROKE` SAS AIS/LAS cis-window extracts (`data/study1_upgrade/`), plus `T2DGGI` (Suzuki et al., *Nature* 2024; 16,832 cases) and `DIAMANTE` (Mahajan et al., *Nat Genet* 2022) SAS T2D MR replication outputs (`results/presubmission_audit/s1_s2_s3_t2dggi_diamante_sas_mr.tsv`; raw DIAGRAM zips excluded per license).
- **Arm 2 & KIV-2 QC upgrades:** Exon-level `LPA` KIV-2 repeat callability audit across all 24 called pLoFs (`data/presubmission_gwas/vep_lpa_24plofs/`, `s1_lpa_24plof_kiv2_qc.tsv`), 83-subpopulation audit of `coloc.susie` leads (`rs139699952`, `rs55730499`) and SAS instruments (`s1_susie_and_sas_83pop_audit.tsv`), AN-weighted parametric Wahlund bootstrapping (`B = 2,000`, `CAO` outgroup sensitivity), and `Kim et al. (2026)` British South Asian knockout benchmarking (`kim2026_st16_18genes.tsv`, `kim2026_st14_18genes.tsv`).
- **Regenerated graphical abstract:** Updated 600-DPI EJPC Graphical Abstract (`figures/Graphical_Abstract_EJPC_Study1_600dpi.png`).

---

## Repository Structure

```text
.
├── preprocess_gwas_loci.py                      # Streaming cis-locus standardiser
├── arm1_lpa_pcsk9_drug_target_mr.R              # Arm 1A EUR drug-target MR + coloc.abf
├── arm1b_sas_replication_mr.R                   # Arm 1B Pan-UKBB SAS replication
├── arm2_genomeindia_translational_audit.py      # Arm 2A Pan-Indian GenomeIndia & pLoF audit
├── arm2b_genomeindia_83subpop_audit.py          # Arm 2B 83-subpopulation Wahlund audit
├── run_pipeline.sh                              # End-to-end execution commands (v1 + v2)
├── scripts/
│   ├── fetch_cis_gwas.py                        # Tabix extractor (GWAS Catalog & FinnGen)
│   ├── fetch_pan_ukbb_sas.py                    # Pan-UKBB CSA extractor + hg19->hg38 liftover
│   ├── annotate_genomeindia_vep.py              # Ensembl VEP + LOFTEE HC annotator
│   ├── fetch_presubmission_external_gwas.py     # External replication GWAS fetcher
│   ├── run_presubmission_mr_and_susie.R         # coloc.susie, p12 sensitivity & harmonised audit
│   ├── run_cismr_cml_sensitivity.R              # cisMR-cML-DP diagnostic sensitivity
│   ├── run_presubmission_genomeindia_audit.py   # KIV-2 QC, AN calibration & Wahlund bootstrap
│   ├── fix_study1_figure2.py                    # Figure 2 revision renderer
│   ├── regenerate_fixed_figures.py              # Figure regeneration pipeline
│   ├── regenerate_fig_table_revisions.py        # Post-review figure/table updates
│   └── extensions/
│       ├── analyze_ext_finngen_kim_mondal.py    # Kim et al. (2026) ST14/ST16 extraction
│       ├── extract_t2dggi_diamante.py           # Local cis-window extractor (user-supplied zips)
│       ├── run_t2dggi_diamante_all3.py          # T2DGGI & DIAMANTE SAS T2D MR runner
│       └── audit_t2dggi_hits.py                 # Concordance & heterogeneity audit
├── data/
│   ├── gwas/                                    # 6 EUR GRCh38 cis-window .tsv.gz inputs
│   ├── pan_ukbb/                                # 6 Pan-UKBB/UKB-PPP CSA cis-window .tsv.gz inputs
│   ├── study1_upgrade/                          # GLGC 2021 SAS LDL-C (no-UKB) & GIGASTROKE SAS AIS/LAS
│   ├── gnomad/                                  # gnomAD v4 NFE/SAS lookup table
│   ├── genomeindia/                             # VEP/LOFTEE annotated LPA/PCSK9 variants
│   └── presubmission_gwas/vep_lpa_24plofs/      # Cached Ensembl VEP annotations for 24 LPA pLoFs
├── results/
│   ├── arm1_mr/                                 # Primary Arm 1A EUR outputs
│   ├── arm1b_sas/                               # Primary Arm 1B SAS outputs
│   ├── arm2_genomeindia/                        # Arm 2A/2B GenomeIndia outputs
│   └── presubmission_audit/                     # v2 Deep Review, SuSiE, cML, KIV-2, Kim 2026 & T2DGGI TSVs
├── figures/
│   └── Graphical_Abstract_EJPC_Study1_600dpi.png
├── DATA_AVAILABILITY.md
├── CITATION.cff
├── .zenodo.json
├── LICENSE                                      # MIT License
├── requirements.txt
└── install_r_packages.R
```

---

## Redistribution Notice

Per consortium terms, raw `DIAGRAM` summary-statistic archives (`Suzuki.Nature2024.T2DGGI.SAS.sumstats.zip` and `Mahajan.NatGen2022.DIAMANTE-SAS.sumstat.zip`), raw `Kim et al. (2026)` supplement workbooks, 1000 Genomes Phase 3 binary LD panels, and full GenomeIndia archives are **not redistributed** here. Only analysis scripts and compact MR summary tables are included. See [DATA_AVAILABILITY.md](DATA_AVAILABILITY.md) for direct download links and terms.

---

## Software Requirements

- **Python 3.11+** (`pip install -r requirements.txt`)
- **R 4.3+** (tested on `4.6.1`; `Rscript install_r_packages.R`, plus `remotes::install_github("xue-hr/MRcML")` for `cisMR-cML-DP`)
- **PLINK 1.9** (bundled via `genetics.binaRies::get_plink_binary()`, paired with 1000G Phase 3 `EUR` & `SAS` LD panels in `data/ld_ref/`)

## Ethics & License

- **Ethics:** Secondary analysis of anonymized, publicly available summary-level genomic data with an IEC exemption waiver from AIIMS Kalyani (`IEC/AIIMS/Kalyani/Certificate/2026/264`).
- **License:** [MIT License](LICENSE).

## Contact

**Dr. Atanu Kumar Dutta, MD** (Corresponding Author & Principal Investigator)  
Additional Professor, Department of Biochemistry, AIIMS Kalyani, West Bengal, India  
Email: `atanu.biochem@aiimskalyani.edu.in` | ORCID: [0000-0002-8413-3454](https://orcid.org/0000-0002-8413-3454)
