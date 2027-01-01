#!/usr/bin/env Rscript
# ==============================================================================
# Pre-Submission Workstation Suite: Items 1, 2, 3, and 5 (Studies 1, 2 & 3)
#   Item 1: Complete SNP-level harmonised audit + scale/provenance/overlap table
#   Item 2: coloc::runsusie() + coloc::coloc.susie() with ancestry-matched
#           1000G signed LD matrices + p12 prior sensitivity (1e-6 to 1e-4)
#   Item 3: Strictly non-overlapping external replication & MDE80% power bounds
#   Item 5: (S2) SLC5A2 4-SNP LD-aware leave-one-out on CKD & CKDGen eGFR
#           (S3) TMPRSS6/HFE/G6PD triangulation vs MAGIC 2hGlu/FG/HbA1c & T2D
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tibble)
  library(TwoSampleMR)
  library(MendelianRandomization)
  library(coloc)
  library(susieR)
  library(ieugwasr)
  library(genetics.binaRies)
})

PLINK_BIN <- genetics.binaRies::get_plink_binary()
LD_BFILE  <- list(EUR = "data/ld_ref/EUR", SAS = "data/ld_ref/SAS")
OUT_DIR   <- "results/presubmission_audit"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

P_THRESH   <- 5e-8
KB_WINDOW  <- 10000L
P12_GRID   <- c(1e-6, 1e-5, 5e-5, 1e-4)

# Helper: compute effective sample size for binary endpoints or N for continuous
calc_neff <- function(type, n_tot, ncase = NA_real_, nctrl = NA_real_) {
  if (type == "cc" && !is.na(ncase) && !is.na(nctrl) && ncase > 0 && nctrl > 0) {
    return(4.0 / (1.0 / ncase + 1.0 / nctrl))
  }
  return(n_tot)
}

# Helper: minimal detectable effect at 80% power (alpha = 0.05) given MR SE
calc_mde80 <- function(se, type) {
  b_mde <- (1.96 + 0.8416) * se
  if (type == "cc") exp(b_mde) else b_mde
}

# ==============================================================================
# MODULE 0: DATASET PROVENANCE, COHORT OVERLAP & SCALE TABLE (ITEM 1 METADATA)
# ==============================================================================
build_provenance_table <- function() {
  # Verified primary counts from GWAS Catalog v2 API, Pan-UKBB manifest, FinnGen R10/R13 manifests
  rows <- tribble(
    ~study, ~ancestry, ~role, ~trait, ~file_path, ~accession, ~cohort_composition, ~ukb_overlap_pct, ~scale_1sd_unit, ~n_total, ~n_cases, ~n_controls, ~gme_provenance_note,
    # Study 1
    "Study 1", "EUR", "Exposure", "Plasma Lipoprotein(a)", "data/gwas/GCST90468081_UKB_Lpa_GRCh38.tsv.gz", "GCST90468081", "UK Biobank (field 30790)", 100.0, "1-SD rank-INT Lp(a) lowering", 394642, NA, NA, "Not GME",
    "Study 1", "EUR", "Exposure", "Circulating PCSK9", "data/gwas/syn51364943_UKBPPP_PCSK9_GRCh38.tsv.gz", "syn51364943 (syn51468818 EUR)", "UKB-PPP Olink EUR (N=34,090; full multi-ancestry N=54,219)", 100.0, "1-SD NPX PCSK9 lowering", 34090, NA, NA, "EUR discovery subset syn51468818 within syn51364943",
    "Study 1", "EUR", "Outcome", "Coronary Artery Disease", "data/gwas/GCST90132314_Aragam2022_CAD_GRCh38.tsv.gz", "GCST90132314", "Aragam 2022 (CARDIoGRAMplusC4D+UKB+deCODE+HUNT+MGBB)", 35.0, "log-OR CAD per 1-SD lowering", 1165690, 181522, 984168, "Not GME",
    "Study 1", "EUR", "Outcome", "Ischaemic Stroke", "data/gwas/GCST90104540_GIGASTROKE_AIS_GRCh38.tsv.gz", "GCST90104540", "GIGASTROKE EUR", 32.0, "log-OR AIS per 1-SD lowering", 1296908, 62100, 1234808, "Not GME",
    "Study 1", "EUR", "Outcome", "Type 2 Diabetes (Zero-UKB Safety)", "data/gwas/finngen_R10_T2D_GRCh38.tsv.gz", "finngen_R10_T2D", "FinnGen Release 10", 0.0, "log-OR T2D per 1-SD lowering", 400197, 65085, 335112, "Zero UKB overlap",
    "Study 1", "EUR", "Outcome (+ctrl)", "LDL Cholesterol", "data/gwas/GCST90239658_GLGC2021_LDLC_GRCh38.tsv.gz", "GCST90239658", "GLGC 2021 EUR (excl. UKB)", 0.0, "1-SD LDL-C per 1-SD lowering", 1320016, NA, NA, "Not GME",
    "Study 1", "SAS", "Exposure (de novo)", "Plasma Lp(a) CSA", "data/pan_ukbb/PanUKBB_CSA_30790_Lpa_GRCh38.tsv.gz", "PanUKBB_CSA_30790", "Pan-UK Biobank CSA", 100.0, "1-SD INT Lp(a) lowering", 7400, NA, NA, "Single-cohort Pan-UKBB",
    "Study 1", "SAS", "Exposure (de novo)", "Circulating PCSK9 CSA", "data/pan_ukbb/syn51516472_UKBPPP_CSA_PCSK9_GRCh38.tsv.gz", "syn51516472", "UKB-PPP Olink CSA", 100.0, "1-SD NPX PCSK9 lowering", 899, NA, NA, "UKB-PPP CSA subset",
    "Study 1", "SAS", "Outcome", "CAD CSA", "data/pan_ukbb/PanUKBB_CSA_411.4_CAD_GRCh38.tsv.gz", "PanUKBB_CSA_411.4", "Pan-UK Biobank CSA", 100.0, "log-OR CAD", 8524, 1028, 7496, "One-sample UKB CSA caveat noted",
    "Study 1", "SAS", "Outcome", "Ischaemic Stroke CSA", "data/pan_ukbb/PanUKBB_CSA_I63_AIS_GRCh38.tsv.gz", "PanUKBB_CSA_I63", "Pan-UK Biobank CSA", 100.0, "log-OR AIS", 8876, 80, 8796, "Underpowered in SAS (80 cases)",
    "Study 1", "SAS", "Outcome", "T2D CSA", "data/pan_ukbb/PanUKBB_CSA_250.2_T2D_GRCh38.tsv.gz", "PanUKBB_CSA_250.2", "Pan-UK Biobank CSA", 100.0, "log-OR T2D", 8845, 1664, 7181, "One-sample UKB CSA caveat noted",
    # Study 2
    "Study 2", "EUR", "Exposure", "HbA1c (GLP1R/GIPR/SLC5A2)", "data/study2/gwas/EUR_HbA1c_PanUKBB_GRCh38.tsv.gz", "PanUKBB_EUR_30750", "Pan-UK Biobank EUR", 100.0, "1-SD (~0.68% / 7.4 mmol/mol) lower HbA1c", 400825, NA, NA, "Not GME",
    "Study 2", "EUR", "Exposure", "pQTL IL6R", "data/study2/gwas/EUR_IL6R_UKBPPP_GRCh38.tsv.gz", "syn51470461", "UKB-PPP Olink EUR", 100.0, "1-SD sIL-6R lowering/blockade", 34557, NA, NA, "Not GME",
    "Study 2", "EUR", "Exposure", "WBC Count (TYK2)", "data/study2/gwas/EUR_WBC_PanUKBB_GRCh38.tsv.gz", "PanUKBB_EUR_30000", "Pan-UK Biobank EUR", 100.0, "1-SD WBC count lowering", 407990, NA, NA, "Not GME",
    "Study 2", "EUR", "Exposure", "Platelet Count (JAK2)", "data/study2/gwas/EUR_Platelets_PanUKBB_GRCh38.tsv.gz", "PanUKBB_EUR_30080", "Pan-UK Biobank EUR", 100.0, "1-SD platelet count lowering", 407992, NA, NA, "Not GME",
    "Study 2", "EUR", "Exposure", "ALT (HSD17B13/PNPLA3)", "data/study2/gwas/EUR_ALT_PanUKBB_GRCh38.tsv.gz", "PanUKBB_EUR_30620", "Pan-UK Biobank EUR", 100.0, "1-SD INT ALT lowering", 400822, NA, NA, "Not GME",
    "Study 2", "EUR", "Outcome", "CKD (Wuttke 2019 Non-UKB dbGaP)", "data/study2/gwas/EUR_CKD_Wuttke2019_GRCh38.tsv.gz", "GCST008065_nstud23_dbgap", "CKDGen Wuttke 2019 EA nstud23 dbGaP public release (zero UKB)", 0.0, "log-OR CKD", 318839, 27457, 291382, "Public dbGaP N_total_sum=318,839 (full nstud23=41,395/439,303; n_cases prorated at 8.61%)",
    "Study 2", "EUR", "Outcome (Repl)", "CKD (FinnGen R13 Non-UKB)", "data/presubmission_gwas/FinnGenR13_CKD_GRCh38.tsv.gz", "finngen_R13_N14_CHRONKIDNEYDIS", "FinnGen R13 (zero UKB)", 0.0, "log-OR CKD", 492013, 14402, 477611, "Zero UKB overlap",
    "Study 2", "EUR", "Outcome (Repl)", "eGFRcrea (Wuttke 2019 Non-UKB)", "data/presubmission_gwas/Wuttke_CKDGen_eGFR_EA_GCST008059_GRCh38.tsv.gz", "GCST008059_nstud42", "CKDGen Wuttke 2019 EA (nstud42, zero UKB)", 0.0, "1-SD/log-eGFR (Wuttke 2019)", 567460, NA, NA, "Zero UKB overlap",
    "Study 2", "EUR", "Outcome", "MASLD (FinnGen R13 Non-UKB)", "data/study2/gwas/EUR_MASLD_FinnGenR13_GRCh38.tsv.gz", "finngen_R13_NAFLD", "FinnGen R13 (zero UKB)", 0.0, "log-OR MASLD", 500186, 3943, 496243, "Zero UKB overlap",
    "Study 2", "EUR", "Outcome (Repl)", "Biopsy MASLD (Anstee 2020)", "data/presubmission_gwas/Anstee_MASLD_GCST90011885_GRCh38.tsv.gz", "GCST90011885", "European NAFLD Registry (zero UKB)", 0.0, "log-OR biopsy MASLD", 19264, 1483, 17781, "Zero UKB overlap",
    "Study 2", "EUR", "Outcome (Repl)", "Cirrhosis (FinnGen R13 Non-UKB)", "data/presubmission_gwas/FinnGenR13_Cirrhosis_GRCh38.tsv.gz", "finngen_R13_CIRRHOSIS_BROAD", "FinnGen R13 (zero UKB)", 0.0, "log-OR cirrhosis", 500186, 6090, 494096, "Zero UKB overlap",
    "Study 2", "EUR", "Outcome (Repl)", "MRI-PDFF Liver Fat", "data/presubmission_gwas/LiverFat_MRIPDFF_GCST90566817_GRCh38.tsv.gz", "GCST90566817", "UKB MRI Imaging Subcohort", 100.0, "1-SD/pct MRI-PDFF", 27243, NA, NA, "UKB imaging overlap noted",
    "Study 2", "EUR", "Outcome", "Type 2 Diabetes (FinnGen R13)", "data/study2/gwas/EUR_T2D_FinnGenR13_GRCh38.tsv.gz", "finngen_R13_T2D", "FinnGen R13 (zero UKB)", 0.0, "log-OR T2D", 486019, 89727, 396292, "Zero UKB overlap",
    "Study 2", "EUR", "Outcome", "Heart Failure (HERMES)", "data/study2/gwas/EUR_HF_HERMES_GRCh38.tsv.gz", "GCST009541", "HERMES Consortium (Shah 2020)", 38.0, "log-OR HF", 977323, 47309, 930014, "Partial UKB (~38%)",
    "Study 2", "EUR", "Outcome", "Rheumatoid Arthritis (Ishigaki)", "data/study2/gwas/EUR_RA_Ishigaki2022_GRCh38.tsv.gz", "GCST90132223", "Ishigaki 2022 EUR+Multi", 2.0, "log-OR RA", 97173, 22350, 74823, "Minimal/zero UKB overlap",
    "Study 2", "SAS", "Outcome (Repl)", "Creatinine (Genes & Health SAS)", "data/presubmission_gwas/SAS_GH_Creatinine_GCST90448603_GRCh38.tsv.gz", "GCST90448603", "Genes & Health SAS (zero UKB)", 0.0, "1-SD serum creatinine", 38000, NA, NA, "De novo non-UKB SAS",
    # Study 3
    "Study 3", "EUR", "Exposure", "Total Bilirubin (Non-UKB EUR)", "data/study3/gwas/EUR_TotalBilirubin_PMID33441150_GRCh38.tsv.gz", "GCST90012749", "BioVU/MGB/Meta EUR (zero UKB)", 0.0, "1-SD Bilirubin", 56577, NA, NA, "Zero UKB sensitivity track",
    "Study 3", "EUR", "Exposure", "Vitamin B12 (BioVU EUR)", "data/study3/gwas/EUR_VitaminB12_GCST90012772_GRCh38.tsv.gz", "GCST90012772", "BioVU EUR (Dennis 2021, zero UKB)", 0.0, "1-SD Vitamin B12", 19415, NA, NA, "Zero UKB overlap",
    "Study 3", "EUR", "Exposure", "Serum Folate (BioVU EUR)", "data/study3/gwas/EUR_Folate_GCST90012742_GRCh38.tsv.gz", "GCST90012742", "BioVU EUR (Dennis 2021, zero UKB)", 0.0, "1-SD Folate", 5998, NA, NA, "Zero UKB overlap",
    "Study 3", "GME (shared)", "Exposure & Outcome", "Plasma Homocysteine (GME QGP)", "data/study3/gwas/GME_Homocysteine_GCST90013346_GRCh38.tsv.gz", "GCST90013346", "Qatar Genome Program (Thareja 2021)", 0.0, "1-SD Homocysteine (SE=|beta/z|)", 5727, NA, NA, "SHARED single GME cohort evaluated as both EUR and SAS cross-check",
    "Study 3", "SAS", "Exposure (de novo)", "B12 / Folate / HbA1c / MCH (GH SAS)", "data/study3/gwas/SAS_GH_HbA1c_GRCh38.tsv.gz", "GCST90448601/09/14/18", "Genes & Health SAS (zero UKB)", 0.0, "1-SD rank-INT biomarker", 38000, NA, NA, "De novo non-UKB SAS discovery",
    "Study 3", "EUR", "Outcome (Repl)", "MAGIC 2-hour Glucose (Non-UKB)", "data/presubmission_gwas/MAGIC_2hGlu_EUR_GCST90002227_GRCh38.tsv.gz", "GCST90002227", "MAGIC 2021 EUR (zero UKB)", 0.0, "1 mmol/L 2hGlu (BMI-adj)", 63396, NA, NA, "Zero UKB non-glycaemic test",
    "Study 3", "EUR", "Outcome (Repl)", "MAGIC Fasting Glucose (Non-UKB)", "data/presubmission_gwas/MAGIC_FG_EUR_GCST90002232_GRCh38.tsv.gz", "GCST90002232", "MAGIC 2021 EUR (zero UKB)", 0.0, "1 mmol/L FG (BMI-adj)", 200622, NA, NA, "Zero UKB non-glycaemic test",
    "Study 3", "SAS", "Outcome (Repl)", "MAGIC Fasting Glucose SAS (Non-UKB)", "data/presubmission_gwas/MAGIC_FG_SAS_GCST90002234_GRCh38.tsv.gz", "GCST90002234", "MAGIC 2021 SAS (LOLIPOP/RHS/SINDI, zero UKB)", 0.0, "1 mmol/L FG (BMI-adj)", 9343, NA, NA, "De novo non-UKB SAS glycemic control",
    "Study 3", "EUR", "Exposure/Out (Repl)", "MAGIC HbA1c EUR (Non-UKB)", "data/presubmission_gwas/MAGIC_HbA1c_EUR_GCST90002244_GRCh38.tsv.gz", "GCST90002244", "MAGIC 2021 EUR (zero UKB)", 0.0, "1% HbA1c", 146806, NA, NA, "Non-UKB HbA1c replication check",
    "Study 3", "SAS", "Outcome (Repl)", "Random Glucose (GH SAS Non-UKB)", "data/presubmission_gwas/SAS_GH_RandomGlucose_GCST90448611_GRCh38.tsv.gz", "GCST90448611", "Genes & Health SAS (zero UKB)", 0.0, "1-SD random glucose", 38000, NA, NA, "De novo non-UKB SAS negative control"
  ) %>%
    rowwise() %>%
    mutate(n_eff = round(calc_neff(ifelse(is.na(n_cases), "quant", "cc"), n_total, n_cases, n_controls), 1)) %>%
    ungroup()

  fwrite(rows, file.path(OUT_DIR, "presubmission_dataset_provenance_and_scale.csv"))
  cat("[ITEM 1] Wrote dataset provenance & scale table:", nrow(rows), "rows\n")
  rows
}

# ==============================================================================
# SHARED HELPERS FOR CIS READING, HARMONISATION AUDIT & SIGNED LD MATRIX
# ==============================================================================
read_cis_dt <- function(fpath, chr_str, pos_min, pos_max) {
  if (!file.exists(fpath)) return(NULL)
  dt <- fread(fpath, na.strings = c("NA", "NaN", "", "."))
  dt[, chr := as.character(chr)]
  dt[chr %in% c("23", "x"), chr := "X"]
  dt[, effect_allele := toupper(as.character(effect_allele))]
  dt[, other_allele  := toupper(as.character(other_allele))]
  dt[, eaf  := suppressWarnings(as.numeric(eaf))]
  dt[, beta := suppressWarnings(as.numeric(beta))]
  dt[, se   := suppressWarnings(as.numeric(se))]
  dt[, pval := suppressWarnings(as.numeric(pval))]
  dt <- dt[chr == chr_str & pos_grch38 >= pos_min & pos_grch38 <= pos_max &
             !is.na(beta) & !is.na(se) & se > 0 & !is.na(pval) &
             nchar(effect_allele) == 1 & nchar(other_allele) == 1]
  dt <- dt[order(pval)][!duplicated(rsid)]
  dt
}

backfill_eaf <- function(dt, ref_dt) {
  if (is.null(dt) || nrow(dt) == 0 || is.null(ref_dt) || nrow(ref_dt) == 0) return(dt)
  miss <- which(is.na(dt$eaf) | dt$eaf <= 0 | dt$eaf >= 1)
  if (length(miss) == 0) return(dt)
  rmap <- ref_dt[!is.na(eaf) & eaf > 0 & eaf < 1, .(chr, pos_grch38, rea = effect_allele, roa = other_allele, reaf = eaf)]
  rmap <- rmap[!duplicated(paste(chr, pos_grch38, rea, roa, sep = ":"))]
  sub <- dt[miss, .(row_id = miss, chr, pos_grch38, effect_allele, other_allele)]
  m <- merge(sub, rmap, by = c("chr", "pos_grch38"), all.x = TRUE, allow.cartesian = TRUE)
  m[, ae := fifelse(effect_allele == rea & other_allele == roa, reaf,
            fifelse(effect_allele == roa & other_allele == rea, 1 - reaf, NA_real_))]
  m <- m[!is.na(ae)][!duplicated(row_id)]
  if (nrow(m) > 0) dt[m$row_id, eaf := m$ae]
  dt
}

clump_locus <- function(dt, r2_thresh, bfile, eid) {
  sig <- dt[pval <= P_THRESH & grepl("^rs[0-9]+", rsid)]
  is_pal <- ((sig$effect_allele %in% c("A","T") & sig$other_allele %in% c("A","T")) |
             (sig$effect_allele %in% c("C","G") & sig$other_allele %in% c("C","G")))
  is_amb <- is_pal & (is.na(sig$eaf) | abs(sig$eaf - 0.50) <= 0.08)
  sig <- sig[!is_amb]
  if (nrow(sig) == 0) return(NULL)
  if (sig$chr[1] == "X") return(sig[order(pval)][1])
  cl <- suppressMessages(suppressWarnings(tryCatch(
    ieugwasr::ld_clump(tibble(rsid = sig$rsid, pval = sig$pval, id = eid),
                       clump_kb = KB_WINDOW, clump_r2 = r2_thresh, clump_p = 1,
                       plink_bin = PLINK_BIN, bfile = bfile),
    error = function(e) NULL
  )))
  if (is.null(cl) || nrow(cl) == 0) return(NULL)
  sig[rsid %in% cl$rsid]
}

audit_harmonise <- function(study, target, ancestry, source_mode, ld_setting, exp_sel, out_dt,
                            exp_label, out_label, out_type, n_out, ukb_overlap_pct, scale_note,
                            mimic_sign = 1) {
  if (is.null(exp_sel) || is.null(out_dt) || nrow(exp_sel) == 0 || nrow(out_dt) == 0) return(NULL)
  e_sub <- copy(exp_sel)
  e_sub[, beta_scaled := beta * mimic_sign]
  o_sub <- out_dt[rsid %in% e_sub$rsid]
  if (nrow(o_sub) == 0) return(NULL)

  ef <- TwoSampleMR::format_data(as.data.frame(e_sub), type = "exposure",
          snp_col = "rsid", beta_col = "beta_scaled", se_col = "se", eaf_col = "eaf",
          effect_allele_col = "effect_allele", other_allele_col = "other_allele",
          pval_col = "pval", chr_col = "chr", pos_col = "pos_grch38")
  ef$exposure <- exp_label; ef$id.exposure <- target

  of <- TwoSampleMR::format_data(as.data.frame(o_sub), type = "outcome",
          snp_col = "rsid", beta_col = "beta", se_col = "se", eaf_col = "eaf",
          effect_allele_col = "effect_allele", other_allele_col = "other_allele",
          pval_col = "pval", chr_col = "chr", pos_col = "pos_grch38")
  of$outcome <- out_label; of$id.outcome <- out_label; of$samplesize.outcome <- n_out

  # Run action = 1 (logs palindromes without dropping) and compute action = 2 mr_keep flag
  h1 <- suppressMessages(TwoSampleMR::harmonise_data(ef, of, action = 1))
  h2 <- suppressMessages(TwoSampleMR::harmonise_data(ef, of, action = 2))
  keep2_map <- setNames(h2$mr_keep, h2$SNP)
  h1$kept_action2 <- ifelse(h1$SNP %in% names(keep2_map), keep2_map[h1$SNP], FALSE)
  h1$ambiguous_palindromic_dropped <- h1$palindromic & !h1$kept_action2

  # Add F_stat and approximate per-SNP R2
  h1$f_stat <- (h1$beta.exposure / h1$se.exposure)^2
  h1$r2_per_snp <- ifelse(!is.na(h1$eaf.exposure) & h1$eaf.exposure > 0 & h1$eaf.exposure < 1,
                          2 * h1$eaf.exposure * (1 - h1$eaf.exposure) * h1$beta.exposure^2, NA_real_)
  h1$study <- study
  h1$target <- target
  h1$ancestry <- ancestry
  h1$source_mode <- source_mode
  h1$ld_setting <- ld_setting
  h1$scale_1sd_note <- scale_note
  h1$ukb_overlap_pct <- ukb_overlap_pct
  h1$outcome_type <- out_type
  h1$outcome_neff <- n_out
  h1[, c("study","target","ancestry","source_mode","ld_setting","SNP","chr.exposure","pos.exposure",
         "effect_allele.exposure","other_allele.exposure","eaf.exposure","beta.exposure","se.exposure","pval.exposure",
         "effect_allele.outcome","other_allele.outcome","eaf.outcome","beta.outcome","se.outcome","pval.outcome",
         "palindromic","ambiguous","kept_action2","ambiguous_palindromic_dropped",
         "f_stat","r2_per_snp","scale_1sd_note","ukb_overlap_pct","outcome_type","outcome_neff")]
}

get_signed_ld <- function(snps, ea_vec, bfile) {
  if (length(snps) < 2) return(NULL)
  raw <- suppressMessages(suppressWarnings(tryCatch(
    ieugwasr::ld_matrix(variants = snps, with_alleles = TRUE, plink_bin = PLINK_BIN, bfile = bfile),
    error = function(e) NULL
  )))
  if (is.null(raw) || nrow(raw) < 2) return(NULL)
  cn <- colnames(raw); sp <- strsplit(cn, "_")
  mrs <- vapply(sp, `[`, "", 1); ma1 <- vapply(sp, `[`, "", 2)
  com <- intersect(snps, mrs)
  if (length(com) < 2) return(NULL)
  idx <- match(com, mrs); ld <- raw[idx, idx, drop = FALSE]
  s_idx <- match(com, snps)
  fl <- ifelse(toupper(ea_vec[s_idx]) == toupper(ma1[idx]), 1, -1)
  ld <- ld * outer(fl, fl)
  ld <- (ld + t(ld)) / 2; diag(ld) <- 1
  rownames(ld) <- colnames(ld) <- com
  list(ld = ld, snps = com)
}

# ==============================================================================
# MODULE 1: SNP-LEVEL HARMONISED AUDITS ACROSS STUDIES 1, 2, AND 3 (ITEM 1)
# ==============================================================================
run_item1_harmonised_audits <- function() {
  cat("\n=== ITEM 1: Building SNP-level Harmonised Audit Tables ===\n")
  # Study 1 audit (instruments already selected & scaled, re-audited via action=1 & action=2)
  s1_list <- list()
  s1_cfg <- list(
    list(anc="EUR", mode="EUR_discovery", g="LPA", f="data/gwas/GCST90468081_UKB_Lpa_GRCh38.tsv.gz", c="6", s=160331482, e=160864275, ld="EUR",
         outs=list(list("CAD","data/gwas/GCST90132314_Aragam2022_CAD_GRCh38.tsv.gz","cc",calc_neff("cc",1165690,181522,984168),35),
                   list("AIS","data/gwas/GCST90104540_GIGASTROKE_AIS_GRCh38.tsv.gz","cc",calc_neff("cc",1296908,62100,1234808),32),
                   list("T2D_FinnGenR10","data/gwas/finngen_R10_T2D_GRCh38.tsv.gz","cc",calc_neff("cc",400197,65085,335112),0),
                   list("LDLC","data/gwas/GCST90239658_GLGC2021_LDLC_GRCh38.tsv.gz","quant",1320016,0))),
    list(anc="EUR", mode="EUR_discovery", g="PCSK9", f="data/gwas/syn51364943_UKBPPP_PCSK9_GRCh38.tsv.gz", c="1", s=54839447, e=55264852, ld="EUR",
         outs=list(list("CAD","data/gwas/GCST90132314_Aragam2022_CAD_GRCh38.tsv.gz","cc",calc_neff("cc",1165690,181522,984168),35),
                   list("T2D_FinnGenR10","data/gwas/finngen_R10_T2D_GRCh38.tsv.gz","cc",calc_neff("cc",400197,65085,335112),0),
                   list("LDLC","data/gwas/GCST90239658_GLGC2021_LDLC_GRCh38.tsv.gz","quant",1320016,0))),
    list(anc="SAS", mode="SAS_de_novo", g="LPA", f="data/pan_ukbb/PanUKBB_CSA_30790_Lpa_GRCh38.tsv.gz", c="6", s=160331482, e=160864275, ld="SAS",
         outs=list(list("CAD_CSA","data/pan_ukbb/PanUKBB_CSA_411.4_CAD_GRCh38.tsv.gz","cc",calc_neff("cc",8524,1028,7496),100),
                   list("T2D_CSA","data/pan_ukbb/PanUKBB_CSA_250.2_T2D_GRCh38.tsv.gz","cc",calc_neff("cc",8845,1664,7181),100))),
    list(anc="SAS", mode="SAS_de_novo", g="PCSK9", f="data/pan_ukbb/syn51516472_UKBPPP_CSA_PCSK9_GRCh38.tsv.gz", c="1", s=54839447, e=55264852, ld="SAS",
         outs=list(list("CAD_CSA","data/pan_ukbb/PanUKBB_CSA_411.4_CAD_GRCh38.tsv.gz","cc",calc_neff("cc",8524,1028,7496),100)))
  )
  for (item in s1_cfg) {
    edt <- read_cis_dt(item$f, item$c, item$s, item$e)
    for (r2t in c(0.001, 0.10)) {
      cl <- clump_locus(edt, r2t, LD_BFILE[[item$ld]], paste0("S1_", item$g))
      for (o in item$outs) {
        odt <- read_cis_dt(o[[2]], item$c, item$s, item$e)
        s1_list[[length(s1_list) + 1]] <- audit_harmonise("Study 1", item$g, item$anc, item$mode, paste0("r2<",r2t), cl, odt,
                                                           item$g, o[[1]], o[[3]], o[[4]], o[[5]], "1-SD lowering", mimic_sign = -1)
      }
    }
  }
  s1_df <- bind_rows(s1_list)
  fwrite(s1_df, file.path(OUT_DIR, "s1_harmonised_snp_audit.csv"))

  # Study 2 audit (reuse EUR & SAS instruments from results/study2_arm1/study2_arm1_instruments.csv across key endpoints)
  s2_inst <- fread("results/study2_arm1/study2_arm1_instruments.csv")
  s2_loci <- list(
    GLP1R=c("6",38948562,39191303), GIPR=c("19",45568187,45783724), SLC5A2=c("16",31382535,31590770),
    IL6R=c("1",154305193,154569450), TYK2=c("19",10250528,10480608), JAK2=c("9",4885033,5229948),
    HSD17B13=c("4",87201953,87422948), PNPLA3=c("22",43823761,44064488)
  )
  s2_outs <- list(
    CAD=list("data/study2/gwas/EUR_CAD_Aragam2022_GRCh38.tsv.gz","cc",calc_neff("cc",1165690,181522,984168),35),
    T2D=list("data/study2/gwas/EUR_T2D_FinnGenR13_GRCh38.tsv.gz","cc",calc_neff("cc",486019,89727,396292),0),
    CKD_Wuttke=list("data/study2/gwas/EUR_CKD_Wuttke2019_GRCh38.tsv.gz","cc",calc_neff("cc",318839,27457,291382),0),
    CKD_FG13=list("data/presubmission_gwas/FinnGenR13_CKD_GRCh38.tsv.gz","cc",calc_neff("cc",492013,14402,477611),0),
    eGFR_Wuttke=list("data/presubmission_gwas/Wuttke_CKDGen_eGFR_EA_GCST008059_GRCh38.tsv.gz","quant",567460,0),
    MASLD_FG13=list("data/study2/gwas/EUR_MASLD_FinnGenR13_GRCh38.tsv.gz","cc",calc_neff("cc",500186,3943,496243),0),
    MASLD_Anstee=list("data/presubmission_gwas/Anstee_MASLD_GCST90011885_GRCh38.tsv.gz","cc",calc_neff("cc",19264,1483,17781),0),
    Cirrhosis_FG13=list("data/presubmission_gwas/FinnGenR13_Cirrhosis_GRCh38.tsv.gz","cc",calc_neff("cc",500186,6090,494096),0)
  )
  s2_list <- list()
  for (i in seq_len(nrow(s2_inst))) {
    # handled grouped below for efficiency
  }
  s2_mimic <- c(GLP1R=-1, GIPR=-1, SLC5A2=-1, IL6R=1, TYK2=1, JAK2=-1, HSD17B13=-1, PNPLA3=-1)
  grps2 <- unique(s2_inst[, .(target, ancestry, ld_setting, exposure)])
  for (idx in seq_len(nrow(grps2))) {
    tg <- grps2$target[idx]; an <- grps2$ancestry[idx]; lds <- grps2$ld_setting[idx]
    sub_exp <- s2_inst[target == tg & ancestry == an & ld_setting == lds]
    loc <- s2_loci[[tg]]; cc <- loc[1]; ps <- as.numeric(loc[2]); pe <- as.numeric(loc[3])
    srcm <- ifelse(an == "EUR", "EUR_discovery", "SAS_de_novo")
    ms2 <- unname(s2_mimic[tg]); if (is.na(ms2)) ms2 <- 1
    for (onm in names(s2_outs)) {
      om <- s2_outs[[onm]]
      odt <- read_cis_dt(om[[1]], cc, ps, pe)
      s2_list[[length(s2_list)+1]] <- audit_harmonise("Study 2", tg, an, srcm, lds, sub_exp, odt,
                                                        grps2$exposure[idx], onm, om[[2]], om[[3]], om[[4]], "1-SD drug-mimic scaled", mimic_sign = ms2)
    }
  }
  s2_df <- bind_rows(s2_list)
  fwrite(s2_df, file.path(OUT_DIR, "s2_harmonised_snp_audit.csv"))

  # Study 3 audit
  s3_inst <- fread("results/study3_arm1/study3_arm1_instruments.csv")
  s3_loci <- list(
    UGT1A1=c("2",233560262,233973313), FUT2=c("19",48495953,48905951), TCN2=c("22",30407003,30830712),
    CUBN=c("10",16623966,17329970), MTHFR=c("1",11585723,12006455),
    TMPRSS6=c("22",36865005,37310890), HFE=c("6",25887226,26298343), G6PD=c("X",154317825,154747584)
  )
  s3_outs <- list(
    T2D_FG13=list("data/study3/gwas/EUR_T2D_FinnGenR13_GRCh38.tsv.gz","cc",calc_neff("cc",486019,89727,396292),0),
    FG_PanUKBB=list("data/study3/gwas/EUR_FG_PanUKBB_GRCh38.tsv.gz","quant",366759,100),
    FG_MAGIC_EUR=list("data/presubmission_gwas/MAGIC_FG_EUR_GCST90002232_GRCh38.tsv.gz","quant",200622,0),
    Glu2h_MAGIC_EUR=list("data/presubmission_gwas/MAGIC_2hGlu_EUR_GCST90002227_GRCh38.tsv.gz","quant",63396,0),
    FG_MAGIC_SAS=list("data/presubmission_gwas/MAGIC_FG_SAS_GCST90002234_GRCh38.tsv.gz","quant",9343,0),
    RandGlu_GH_SAS=list("data/presubmission_gwas/SAS_GH_RandomGlucose_GCST90448611_GRCh38.tsv.gz","quant",38000,0),
    Cholelith_FG13=list("data/study3/gwas/EUR_Cholelithiasis_FinnGenR13_GRCh38.tsv.gz","cc",calc_neff("cc",485995,52042,433953),0),
    B12Anemia_FG13=list("data/study3/gwas/EUR_B12DefAnemia_FinnGenR13_GRCh38.tsv.gz","cc",calc_neff("cc",479345,4568,474777),0),
    Hcy_GME=list("data/study3/gwas/GME_Homocysteine_GCST90013346_GRCh38.tsv.gz","quant",5727,0)
  )
  s3_list <- list()
  grps3 <- unique(s3_inst[, .(track_id, target, ancestry, ld_setting, exposure)])
  for (idx in seq_len(nrow(grps3))) {
    tr <- grps3$track_id[idx]; tg <- grps3$target[idx]; an <- grps3$ancestry[idx]; lds <- grps3$ld_setting[idx]
    sub_exp <- s3_inst[track_id == tr & ld_setting == lds]
    loc <- s3_loci[[tg]]; cc <- loc[1]; ps <- as.numeric(loc[2]); pe <- as.numeric(loc[3])
    srcm <- ifelse(grepl("nonUKB", tr), "EUR_nonUKB", ifelse(grepl("GME", tr), "GME_shared", ifelse(an == "EUR", "EUR_discovery", "SAS_de_novo")))
    ms3 <- ifelse(grepl("HbA1c", tr), -1, 1)
    for (onm in names(s3_outs)) {
      om <- s3_outs[[onm]]
      odt <- read_cis_dt(om[[1]], cc, ps, pe)
      s3_list[[length(s3_list)+1]] <- audit_harmonise("Study 3", tg, an, srcm, lds, sub_exp, odt,
                                                        grps3$exposure[idx], onm, om[[2]], om[[3]], om[[4]],
                                                        ifelse(ms3 == -1, "1-SD lower HbA1c", "1-SD higher exposure"), mimic_sign = ms3)
    }
  }
  s3_df <- bind_rows(s3_list)
  fwrite(s3_df, file.path(OUT_DIR, "s3_harmonised_snp_audit.csv"))
  cat("[ITEM 1] Saved S1(", nrow(s1_df), "), S2(", nrow(s2_df), "), S3(", nrow(s3_df), ") harmonised SNP audit rows.\n")
}

# ==============================================================================
# MODULE 2: MULTI-SIGNAL SuSiE COLOCALISATION + p12 SENSITIVITY (ITEM 2)
# ==============================================================================
fit_runsusie_safe <- function(ds, com, R) {
  fit <- suppressMessages(suppressWarnings(tryCatch(
    coloc::runsusie(ds, L=10, max_iter=400, repeat_until_convergence=FALSE),
    error=function(e) NULL
  )))
  if (!is.null(fit)) return(list(fit=fit, reg="lam=0"))
  for (lam in c(0.01, 0.05)) {
    Rr <- (1 - lam) * R + diag(lam, nrow(R))
    rownames(Rr) <- com; colnames(Rr) <- com
    ds_r <- ds; ds_r$LD <- Rr
    fit <- suppressMessages(suppressWarnings(tryCatch(
      coloc::runsusie(ds_r, L=10, max_iter=400, repeat_until_convergence=FALSE, estimate_residual_variance=FALSE),
      error=function(e) NULL
    )))
    if (!is.null(fit)) return(list(fit=fit, reg=sprintf("lam=%.2f", lam)))
  }
  list(fit=NULL, reg="unconverged")
}

run_one_susie_coloc <- function(study, label, ancestry, chr_str, pos_min, pos_max,
                                f1, type1, n1, nca1, f2, type2, n2, nca2, eaf_ref_file = NULL) {
  d1 <- read_cis_dt(f1, chr_str, pos_min, pos_max)
  d2 <- read_cis_dt(f2, chr_str, pos_min, pos_max)
  if (!is.null(eaf_ref_file) && file.exists(eaf_ref_file)) {
    rdt <- read_cis_dt(eaf_ref_file, chr_str, pos_min, pos_max)
    d1 <- backfill_eaf(d1, rdt)
    d2 <- backfill_eaf(d2, rdt)
  }
  if (is.null(d1) || is.null(d2) || nrow(d1) < 25 || nrow(d2) < 25) return(NULL)

  m <- merge(
    d1[, .(rsid, chr, pos_grch38, ea1=effect_allele, oa1=other_allele, eaf1=eaf, b1=beta, se1=se)],
    d2[, .(rsid, ea2=effect_allele, oa2=other_allele, eaf2=eaf, b2=beta, se2=se)],
    by = "rsid"
  )
  m[, sign2 := fifelse(ea1 == ea2 & oa1 == oa2, 1, fifelse(ea1 == oa2 & oa1 == ea2, -1, NA_real_))]
  m <- m[!is.na(sign2)]
  m[, b2 := b2 * sign2]
  m[, maf1 := pmin(eaf1, 1 - eaf1)]
  m[, maf2 := fifelse(!is.na(eaf2) & eaf2 > 0 & eaf2 < 1, pmin(eaf2, 1 - eaf2), maf1)]
  m <- m[!is.na(maf1) & maf1 >= 0.005 & !is.na(maf2) & maf2 >= 0.005 & se1 > 0 & se2 > 0]
  if (nrow(m) < 25) return(NULL)

  # Run coloc.abf across all 4 p12 values first (always available, incl. chrX)
  abf_map <- list()
  for (p12v in P12_GRID) {
    a1 <- list(snp=m$rsid, beta=m$b1, varbeta=m$se1^2, MAF=m$maf1, N=n1, type=type1)
    if (type1 == "quant") a1$sdY <- 1 else a1$s <- nca1 / n1
    a2 <- list(snp=m$rsid, beta=m$b2, varbeta=m$se2^2, MAF=m$maf2, N=n2, type=type2)
    if (type2 == "quant") a2$sdY <- 1 else a2$s <- nca2 / n2
    afit <- NULL
    capture.output({ afit <- suppressMessages(suppressWarnings(tryCatch(coloc.abf(a1, a2, p1=1e-4, p2=1e-4, p12=p12v), error=function(e) NULL))) })
    if (!is.null(afit)) {
      abf_map[[as.character(p12v)]] <- list(pp3=unname(afit$summary["PP.H3.abf"]), pp4=unname(afit$summary["PP.H4.abf"]), nsnps=as.integer(afit$summary["nsnps"]))
    }
  }

  # Run coloc::runsusie + coloc.susie if autosome (chr 1-22)
  pair_rows <- list()
  loc_rows  <- list()
  if (chr_str == "X") {
    for (p12v in P12_GRID) {
      am <- abf_map[[as.character(p12v)]]
      row <- tibble(study=study, comparison=label, ancestry=ancestry, chr=chr_str,
                    n_common_snps=nrow(m), n_ld_snps=0L, susie_cs1=NA_integer_, susie_cs2=NA_integer_,
                    p12=p12v, idx1=NA_integer_, idx2=NA_integer_, hit1=NA_character_, hit2=NA_character_,
                    ld_r2_hit1_hit2=NA_real_, susie_PP.H3=NA_real_, susie_PP.H4=NA_real_,
                    abf_PP.H3=am$pp3, abf_PP.H4=am$pp4, method_note="chrX omitted in 1kg.v3 .bim; coloc.abf p12 grid reported")
      pair_rows[[length(pair_rows)+1]] <- row
      loc_rows[[length(loc_rows)+1]] <- row
    }
    return(list(pairs = bind_rows(pair_rows), locus = bind_rows(loc_rows)))
  }

  ld_obj <- get_signed_ld(m$rsid, m$ea1, LD_BFILE[[ancestry]])
  if (is.null(ld_obj)) return(NULL)
  com <- ld_obj$snps; R <- ld_obj$ld
  mc <- m[match(com, m$rsid)]
  ds1 <- list(snp=com, position=mc$pos_grch38, beta=mc$b1, varbeta=mc$se1^2, MAF=mc$maf1, N=n1, type=type1, LD=R)
  if (type1 == "quant") ds1$sdY <- 1 else ds1$s <- nca1 / n1
  ds2 <- list(snp=com, position=mc$pos_grch38, beta=mc$b2, varbeta=mc$se2^2, MAF=mc$maf2, N=n2, type=type2, LD=R)
  if (type2 == "quant") ds2$sdY <- 1 else ds2$s <- nca2 / n2

  f1_res <- fit_runsusie_safe(ds1, com, R)
  f2_res <- fit_runsusie_safe(ds2, com, R)
  s1 <- f1_res$fit; s2 <- f2_res$fit
  cs1 <- if (!is.null(s1) && !is.null(s1$sets$cs)) length(s1$sets$cs) else 0L
  cs2 <- if (!is.null(s2) && !is.null(s2$sets$cs)) length(s2$sets$cs) else 0L
  conv_note <- if (f1_res$reg == "lam=0" && f2_res$reg == "lam=0") {
    "coloc.susie converged"
  } else {
    sprintf("coloc.susie converged (out-of-sample LD ridge: s1=%s, s2=%s)", f1_res$reg, f2_res$reg)
  }

  for (p12v in P12_GRID) {
    am <- abf_map[[as.character(p12v)]]
    cs_res <- if (cs1 > 0 && cs2 > 0) suppressMessages(suppressWarnings(tryCatch(coloc::coloc.susie(s1, s2, p1=1e-4, p2=1e-4, p12=p12v), error=function(e) NULL))) else NULL
    if (!is.null(cs_res) && !is.null(cs_res$summary) && nrow(cs_res$summary) > 0) {
      sm <- as_tibble(cs_res$summary)
      sm$ld_r2_hit1_hit2 <- mapply(function(h1, h2) {
        if (h1 %in% rownames(R) && h2 %in% colnames(R)) (R[h1, h2])^2 else NA_real_
      }, sm$hit1, sm$hit2)
      for (k in seq_len(nrow(sm))) {
        pair_rows[[length(pair_rows)+1]] <- tibble(
          study=study, comparison=label, ancestry=ancestry, chr=chr_str,
          n_common_snps=nrow(m), n_ld_snps=length(com), susie_cs1=cs1, susie_cs2=cs2,
          p12=p12v, idx1=sm$idx1[k], idx2=sm$idx2[k], hit1=sm$hit1[k], hit2=sm$hit2[k],
          ld_r2_hit1_hit2=sm$ld_r2_hit1_hit2[k],
          susie_PP.H3=sm$PP.H3.abf[k], susie_PP.H4=sm$PP.H4.abf[k],
          abf_PP.H3=am$pp3, abf_PP.H4=am$pp4, method_note=conv_note
        )
      }
      best_k <- which.max(sm$PP.H4.abf)
      loc_rows[[length(loc_rows)+1]] <- tibble(
        study=study, comparison=label, ancestry=ancestry, chr=chr_str,
        n_common_snps=nrow(m), n_ld_snps=length(com), susie_cs1=cs1, susie_cs2=cs2,
        p12=p12v, idx1=sm$idx1[best_k], idx2=sm$idx2[best_k], hit1=sm$hit1[best_k], hit2=sm$hit2[best_k],
        ld_r2_hit1_hit2=sm$ld_r2_hit1_hit2[best_k],
        susie_PP.H3=sm$PP.H3.abf[best_k], susie_PP.H4=sm$PP.H4.abf[best_k],
        abf_PP.H3=am$pp3, abf_PP.H4=am$pp4, method_note=conv_note
      )
    } else {
      row <- tibble(study=study, comparison=label, ancestry=ancestry, chr=chr_str,
                    n_common_snps=nrow(m), n_ld_snps=length(com), susie_cs1=cs1, susie_cs2=cs2,
                    p12=p12v, idx1=NA_integer_, idx2=NA_integer_, hit1=NA_character_, hit2=NA_character_,
                    ld_r2_hit1_hit2=NA_real_, susie_PP.H3=NA_real_, susie_PP.H4=NA_real_,
                    abf_PP.H3=am$pp3, abf_PP.H4=am$pp4,
                    method_note=sprintf("runsusie cs1=%d (%s) cs2=%d (%s); fallback to coloc.abf", cs1, f1_res$reg, cs2, f2_res$reg))
      pair_rows[[length(pair_rows)+1]] <- row
      loc_rows[[length(loc_rows)+1]] <- row
    }
  }
  list(pairs = bind_rows(pair_rows), locus = bind_rows(loc_rows))
}

run_item2_susie_suite <- function() {
  cat("\n=== ITEM 2: Running coloc.runsusie + coloc.susie & p12 sensitivity across S1-S3 ===\n")
  specs <- list(
    # Study 1
    list("Study 1", "LPA_vs_CAD_EUR", "EUR", "6", 160331482, 160864275,
         "data/gwas/GCST90468081_UKB_Lpa_GRCh38.tsv.gz", "quant", 394642, NA,
         "data/gwas/GCST90132314_Aragam2022_CAD_GRCh38.tsv.gz", "cc", 1165690, 181522, NULL),
    list("Study 1", "LPA_vs_AIS_EUR", "EUR", "6", 160331482, 160864275,
         "data/gwas/GCST90468081_UKB_Lpa_GRCh38.tsv.gz", "quant", 394642, NA,
         "data/gwas/GCST90104540_GIGASTROKE_AIS_GRCh38.tsv.gz", "cc", 1296908, 62100, NULL),
    list("Study 1", "LPA_vs_T2D_FinnGenR10", "EUR", "6", 160331482, 160864275,
         "data/gwas/GCST90468081_UKB_Lpa_GRCh38.tsv.gz", "quant", 394642, NA,
         "data/gwas/finngen_R10_T2D_GRCh38.tsv.gz", "cc", 400197, 65085, NULL),
    list("Study 1", "PCSK9_vs_CAD_EUR", "EUR", "1", 54839447, 55264852,
         "data/gwas/syn51364943_UKBPPP_PCSK9_GRCh38.tsv.gz", "quant", 34090, NA,
         "data/gwas/GCST90132314_Aragam2022_CAD_GRCh38.tsv.gz", "cc", 1165690, 181522, NULL),
    list("Study 1", "PCSK9_vs_CAD_SAS", "SAS", "1", 54839447, 55264852,
         "data/pan_ukbb/syn51516472_UKBPPP_CSA_PCSK9_GRCh38.tsv.gz", "quant", 899, NA,
         "data/pan_ukbb/PanUKBB_CSA_411.4_CAD_GRCh38.tsv.gz", "cc", 8524, 1028, NULL),
    list("Study 1", "LPA_vs_CAD_SAS", "SAS", "6", 160331482, 160864275,
         "data/pan_ukbb/PanUKBB_CSA_30790_Lpa_GRCh38.tsv.gz", "quant", 7400, NA,
         "data/pan_ukbb/PanUKBB_CSA_411.4_CAD_GRCh38.tsv.gz", "cc", 8524, 1028, NULL),
    # Study 2
    list("Study 2", "PNPLA3_ALT_vs_MASLD_FinnGenR13", "EUR", "22", 43823761, 44064488,
         "data/study2/gwas/EUR_ALT_PanUKBB_GRCh38.tsv.gz", "quant", 400822, NA,
         "data/study2/gwas/EUR_MASLD_FinnGenR13_GRCh38.tsv.gz", "cc", 500186, 3943, NULL),
    list("Study 2", "PNPLA3_ALT_vs_BiopsyMASLD_Anstee", "EUR", "22", 43823761, 44064488,
         "data/study2/gwas/EUR_ALT_PanUKBB_GRCh38.tsv.gz", "quant", 400822, NA,
         "data/presubmission_gwas/Anstee_MASLD_GCST90011885_GRCh38.tsv.gz", "cc", 19264, 1483, "data/study2/gwas/EUR_ALT_PanUKBB_GRCh38.tsv.gz"),
    list("Study 2", "PNPLA3_ALT_vs_Cirrhosis_FinnGenR13", "EUR", "22", 43823761, 44064488,
         "data/study2/gwas/EUR_ALT_PanUKBB_GRCh38.tsv.gz", "quant", 400822, NA,
         "data/presubmission_gwas/FinnGenR13_Cirrhosis_GRCh38.tsv.gz", "cc", 500186, 6090, NULL),
    list("Study 2", "PNPLA3_ALT_vs_LiverFat_MRIPDFF", "EUR", "22", 43823761, 44064488,
         "data/study2/gwas/EUR_ALT_PanUKBB_GRCh38.tsv.gz", "quant", 400822, NA,
         "data/presubmission_gwas/LiverFat_MRIPDFF_GCST90566817_GRCh38.tsv.gz", "quant", 27243, NA, NULL),
    list("Study 2", "PNPLA3_ALT_vs_CAD", "EUR", "22", 43823761, 44064488,
         "data/study2/gwas/EUR_ALT_PanUKBB_GRCh38.tsv.gz", "quant", 400822, NA,
         "data/study2/gwas/EUR_CAD_Aragam2022_GRCh38.tsv.gz", "cc", 1165690, 181522, NULL),
    list("Study 2", "HSD17B13_ALT_vs_MASLD_FinnGenR13", "EUR", "4", 87201953, 87422948,
         "data/study2/gwas/EUR_ALT_PanUKBB_GRCh38.tsv.gz", "quant", 400822, NA,
         "data/study2/gwas/EUR_MASLD_FinnGenR13_GRCh38.tsv.gz", "cc", 500186, 3943, NULL),
    list("Study 2", "HSD17B13_ALT_vs_BiopsyMASLD_Anstee", "EUR", "4", 87201953, 87422948,
         "data/study2/gwas/EUR_ALT_PanUKBB_GRCh38.tsv.gz", "quant", 400822, NA,
         "data/presubmission_gwas/Anstee_MASLD_GCST90011885_GRCh38.tsv.gz", "cc", 19264, 1483, "data/study2/gwas/EUR_ALT_PanUKBB_GRCh38.tsv.gz"),
    list("Study 2", "HSD17B13_ALT_vs_CKD_Wuttke", "EUR", "4", 87201953, 87422948,
         "data/study2/gwas/EUR_ALT_PanUKBB_GRCh38.tsv.gz", "quant", 400822, NA,
         "data/study2/gwas/EUR_CKD_Wuttke2019_GRCh38.tsv.gz", "cc", 318839, 27457, NULL),
    list("Study 2", "HSD17B13_ALT_vs_CKD_FinnGenR13", "EUR", "4", 87201953, 87422948,
         "data/study2/gwas/EUR_ALT_PanUKBB_GRCh38.tsv.gz", "quant", 400822, NA,
         "data/presubmission_gwas/FinnGenR13_CKD_GRCh38.tsv.gz", "cc", 492013, 14402, NULL),
    list("Study 2", "SLC5A2_HbA1c_vs_CKD_Wuttke", "EUR", "16", 31382535, 31590770,
         "data/study2/gwas/EUR_HbA1c_PanUKBB_GRCh38.tsv.gz", "quant", 400825, NA,
         "data/study2/gwas/EUR_CKD_Wuttke2019_GRCh38.tsv.gz", "cc", 318839, 27457, NULL),
    list("Study 2", "SLC5A2_HbA1c_vs_CKD_FinnGenR13", "EUR", "16", 31382535, 31590770,
         "data/study2/gwas/EUR_HbA1c_PanUKBB_GRCh38.tsv.gz", "quant", 400825, NA,
         "data/presubmission_gwas/FinnGenR13_CKD_GRCh38.tsv.gz", "cc", 492013, 14402, NULL),
    list("Study 2", "SLC5A2_HbA1c_vs_eGFR_Wuttke", "EUR", "16", 31382535, 31590770,
         "data/study2/gwas/EUR_HbA1c_PanUKBB_GRCh38.tsv.gz", "quant", 400825, NA,
         "data/presubmission_gwas/Wuttke_CKDGen_eGFR_EA_GCST008059_GRCh38.tsv.gz", "quant", 567460, NA, NULL),
    list("Study 2", "GLP1R_HbA1c_vs_T2D_FinnGenR13", "EUR", "6", 38948562, 39191303,
         "data/study2/gwas/EUR_HbA1c_PanUKBB_GRCh38.tsv.gz", "quant", 400825, NA,
         "data/study2/gwas/EUR_T2D_FinnGenR13_GRCh38.tsv.gz", "cc", 486019, 89727, NULL),
    list("Study 2", "GIPR_HbA1c_vs_T2D_FinnGenR13", "EUR", "19", 45568187, 45783724,
         "data/study2/gwas/EUR_HbA1c_PanUKBB_GRCh38.tsv.gz", "quant", 400825, NA,
         "data/study2/gwas/EUR_T2D_FinnGenR13_GRCh38.tsv.gz", "cc", 486019, 89727, NULL),
    list("Study 2", "IL6R_pQTL_vs_CRP_EUR", "EUR", "1", 154305193, 154569450,
         "data/study2/gwas/EUR_IL6R_UKBPPP_GRCh38.tsv.gz", "quant", 34557, NA,
         "data/study2/gwas/EUR_CRP_PanUKBB_GRCh38.tsv.gz", "quant", 400094, NA, NULL),
    list("Study 2", "IL6R_pQTL_vs_RA_EUR", "EUR", "1", 154305193, 154569450,
         "data/study2/gwas/EUR_IL6R_UKBPPP_GRCh38.tsv.gz", "quant", 34557, NA,
         "data/study2/gwas/EUR_RA_Ishigaki2022_GRCh38.tsv.gz", "cc", 97173, 22350, "data/study2/gwas/EUR_IL6R_UKBPPP_GRCh38.tsv.gz"),
    list("Study 2", "IL6R_pQTL_vs_CAD_EUR", "EUR", "1", 154305193, 154569450,
         "data/study2/gwas/EUR_IL6R_UKBPPP_GRCh38.tsv.gz", "quant", 34557, NA,
         "data/study2/gwas/EUR_CAD_Aragam2022_GRCh38.tsv.gz", "cc", 1165690, 181522, NULL),
    list("Study 2", "IL6R_pQTL_vs_CRP_SAS", "SAS", "1", 154305193, 154569450,
         "data/study2/gwas/SAS_IL6R_UKBPPP_GRCh38.tsv.gz", "quant", 899, NA,
         "data/study2/gwas/SAS_PanUKBB_CRP_GRCh38.tsv.gz", "quant", 8397, NA, NULL),
    # Study 3 (HbA1c principal loci + Micronutrients)
    list("Study 3", "TMPRSS6_HbA1c_vs_MCH_EUR", "EUR", "22", 36865005, 37310890,
         "data/study3/gwas/EUR_HbA1c_PanUKBB_GRCh38.tsv.gz", "quant", 400825, NA,
         "data/study3/gwas/EUR_MCH_PanUKBB_GRCh38.tsv.gz", "quant", 407992, NA, NULL),
    list("Study 3", "TMPRSS6_HbA1c_vs_2hGlu_MAGIC", "EUR", "22", 36865005, 37310890,
         "data/study3/gwas/EUR_HbA1c_PanUKBB_GRCh38.tsv.gz", "quant", 400825, NA,
         "data/presubmission_gwas/MAGIC_2hGlu_EUR_GCST90002227_GRCh38.tsv.gz", "quant", 63396, NA, "data/study3/gwas/EUR_HbA1c_PanUKBB_GRCh38.tsv.gz"),
    list("Study 3", "TMPRSS6_HbA1c_vs_FG_MAGIC", "EUR", "22", 36865005, 37310890,
         "data/study3/gwas/EUR_HbA1c_PanUKBB_GRCh38.tsv.gz", "quant", 400825, NA,
         "data/presubmission_gwas/MAGIC_FG_EUR_GCST90002232_GRCh38.tsv.gz", "quant", 200622, NA, "data/study3/gwas/EUR_HbA1c_PanUKBB_GRCh38.tsv.gz"),
    list("Study 3", "TMPRSS6_MCH_vs_HbA1c_GH_SAS", "SAS", "22", 36865005, 37310890,
         "data/study3/gwas/SAS_GH_MCH_GRCh38.tsv.gz", "quant", 38000, NA,
         "data/study3/gwas/SAS_GH_HbA1c_GRCh38.tsv.gz", "quant", 38000, NA, NULL),
    list("Study 3", "HFE_HbA1c_vs_MCH_EUR", "EUR", "6", 25887226, 26298343,
         "data/study3/gwas/EUR_HbA1c_PanUKBB_GRCh38.tsv.gz", "quant", 400825, NA,
         "data/study3/gwas/EUR_MCH_PanUKBB_GRCh38.tsv.gz", "quant", 407992, NA, NULL),
    list("Study 3", "HFE_HbA1c_vs_2hGlu_MAGIC", "EUR", "6", 25887226, 26298343,
         "data/study3/gwas/EUR_HbA1c_PanUKBB_GRCh38.tsv.gz", "quant", 400825, NA,
         "data/presubmission_gwas/MAGIC_2hGlu_EUR_GCST90002227_GRCh38.tsv.gz", "quant", 63396, NA, "data/study3/gwas/EUR_HbA1c_PanUKBB_GRCh38.tsv.gz"),
    list("Study 3", "HFE_MCH_vs_HbA1c_GH_SAS", "SAS", "6", 25887226, 26298343,
         "data/study3/gwas/SAS_GH_MCH_GRCh38.tsv.gz", "quant", 38000, NA,
         "data/study3/gwas/SAS_GH_HbA1c_GRCh38.tsv.gz", "quant", 38000, NA, NULL),
    list("Study 3", "UGT1A1_Bilirubin_vs_Cholelith_EUR", "EUR", "2", 233560262, 233973313,
         "data/study3/gwas/EUR_Bilirubin_PanUKBB_GRCh38.tsv.gz", "quant", 399286, NA,
         "data/study3/gwas/EUR_Cholelithiasis_FinnGenR13_GRCh38.tsv.gz", "cc", 485995, 52042, NULL),
    list("Study 3", "CUBN_B12_vs_B12DefAnemia_EUR", "EUR", "10", 16623966, 17329970,
         "data/study3/gwas/EUR_VitaminB12_GCST90012772_GRCh38.tsv.gz", "quant", 19415, NA,
         "data/study3/gwas/EUR_B12DefAnemia_FinnGenR13_GRCh38.tsv.gz", "cc", 479345, 4568, "data/study3/gwas/EUR_B12DefAnemia_FinnGenR13_GRCh38.tsv.gz"),
    list("Study 3", "MTHFR_Folate_vs_Hcy_EUR", "EUR", "1", 11585723, 12006455,
         "data/study3/gwas/EUR_Folate_GCST90012742_GRCh38.tsv.gz", "quant", 5998, NA,
         "data/study3/gwas/GME_Homocysteine_GCST90013346_GRCh38.tsv.gz", "quant", 5727, NA, "data/study3/gwas/EUR_HbA1c_PanUKBB_GRCh38.tsv.gz"),
    list("Study 3", "MTHFR_Folate_vs_Hcy_SAS", "SAS", "1", 11585723, 12006455,
         "data/study3/gwas/SAS_GH_Folate_GRCh38.tsv.gz", "quant", 38000, NA,
         "data/study3/gwas/GME_Homocysteine_GCST90013346_GRCh38.tsv.gz", "quant", 5727, NA, NULL),
    list("Study 3", "G6PD_HbA1c_vs_MCV_chrX_EUR", "EUR", "X", 154317825, 154747584,
         "data/study3/gwas/EUR_HbA1c_PanUKBB_GRCh38.tsv.gz", "quant", 400825, NA,
         "data/study3/gwas/EUR_MCV_PanUKBB_GRCh38.tsv.gz", "quant", 407993, NA, NULL),
    list("Study 3", "G6PD_HbA1c_vs_2hGlu_chrX_EUR", "EUR", "X", 154317825, 154747584,
         "data/study3/gwas/EUR_HbA1c_PanUKBB_GRCh38.tsv.gz", "quant", 400825, NA,
         "data/presubmission_gwas/MAGIC_2hGlu_EUR_GCST90002227_GRCh38.tsv.gz", "quant", 63396, NA, "data/study3/gwas/EUR_HbA1c_PanUKBB_GRCh38.tsv.gz")
  )
  all_p <- list(); all_l <- list()
  for (sp in specs) {
    cat("  ->", sp[[2]], "...", "\n"); flush.console()
    r <- run_one_susie_coloc(sp[[1]],sp[[2]],sp[[3]],sp[[4]],sp[[5]],sp[[6]],sp[[7]],sp[[8]],sp[[9]],sp[[10]],sp[[11]],sp[[12]],sp[[13]],sp[[14]],sp[[15]])
    if (!is.null(r)) {
      all_p[[length(all_p)+1]] <- r$pairs
      all_l[[length(all_l)+1]] <- r$locus
    }
  }
  p_df <- bind_rows(all_p); l_df <- bind_rows(all_l)
  fwrite(p_df, file.path(OUT_DIR, "presubmission_coloc_susie_and_p12.csv"))
  fwrite(l_df, file.path(OUT_DIR, "presubmission_coloc_susie_locus_summary.csv"))
  cat("[ITEM 2] Saved coloc.susie pairs:", nrow(p_df), "| locus summaries:", nrow(l_df), "\n")
}

# ==============================================================================
# MODULE 3: STUDY 2 SLC5A2 LD-AWARE LEAVE-ONE-OUT & EXTERNAL REPLICATION
# ==============================================================================
slc5a2_ld_loo <- function(bx, bxse, by, byse, ld_mat, snps) {
  do.call(rbind, lapply(seq_along(snps), function(drop_i) {
    idx <- setdiff(seq_along(snps), drop_i)
    inp <- mr_input(bx = bx[idx], bxse = bxse[idx], by = by[idx], byse = byse[idx],
                    correlation = ld_mat[idx, idx], snps = snps[idx])
    fit <- mr_ivw(inp, correl = TRUE)
    data.frame(dropped = snps[drop_i], n_snps = length(idx), beta = fit@Estimate, se = fit@StdError,
               or = exp(fit@Estimate), lci = exp(fit@CILower), uci = exp(fit@CIUpper), pval = fit@Pvalue)
  }))
}

run_item5_s2_slc5a2_loo <- function() {
  cat("\n=== ITEM 5-S2: Running SLC5A2 4-SNP LD-Aware Leave-One-Out & CKD/eGFR Replication ===\n")
  ery_qc <- fread("results/study2_arm1/study2_arm1_hba1c_instrument_ery_qc.csv")
  slc_all <- ery_qc[target == "SLC5A2"]
  slc_4   <- slc_all[is_ery_gw_sig == FALSE]  # excludes rs8050500

  outs <- list(
    list(name="CKD_Wuttke2019_nstud23", file="data/study2/gwas/EUR_CKD_Wuttke2019_GRCh38.tsv.gz", type="cc", neff=calc_neff("cc",318839,27457,291382), ukb=0),
    list(name="CKD_FinnGenR13_NonUKB", file="data/presubmission_gwas/FinnGenR13_CKD_GRCh38.tsv.gz", type="cc", neff=calc_neff("cc",492013,14402,477611), ukb=0),
    list(name="eGFRcrea_CKDGen_Wuttke2019_NonUKB", file="data/presubmission_gwas/Wuttke_CKDGen_eGFR_EA_GCST008059_GRCh38.tsv.gz", type="quant", neff=567460, ukb=0),
    list(name="T2D_FinnGenR13_NonUKB", file="data/study2/gwas/EUR_T2D_FinnGenR13_GRCh38.tsv.gz", type="cc", neff=calc_neff("cc",486019,89727,396292), ukb=0)
  )
  loo_rows <- list()
  for (o in outs) {
    odt <- read_cis_dt(o$file, "16", 31300000, 31650000)
    if (is.null(odt) || nrow(odt) == 0) next
    # Test both Glycemic-Pure 4 SNPs (with LOO) and All-5 SNPs (incl rs8050500)
    for (set_nm in c("Glycemic_Pure_4SNP", "All_HbA1c_5SNP")) {
      sub <- if (set_nm == "Glycemic_Pure_4SNP") copy(slc_4) else copy(slc_all)
      sub[, beta_inh := -beta] # per 1-SD lower HbA1c
      m <- merge(sub[, .(rsid, ea1=effect_allele, oa1=other_allele, bx=beta_inh, bxse=se)],
                 odt[, .(rsid, ea2=effect_allele, oa2=other_allele, by=beta, byse=se)], by = "rsid")
      m[, sgn := fifelse(ea1==ea2 & oa1==oa2, 1, fifelse(ea1==oa2 & oa1==ea2, -1, NA_real_))]
      m <- m[!is.na(sgn)]
      m[, by := by * sgn]
      ld_o <- get_signed_ld(m$rsid, m$ea1, LD_BFILE$EUR)
      if (is.null(ld_o)) next
      m <- m[match(ld_o$snps, m$rsid)]
      inp_full <- mr_input(bx=m$bx, bxse=m$bxse, by=m$by, byse=m$byse, correlation=ld_o$ld, snps=m$rsid)
      fit_full <- mr_ivw(inp_full, correl = TRUE)
      loo_rows[[length(loo_rows)+1]] <- tibble(
        outcome = o$name, outcome_type = o$type, neff = o$neff, ukb_overlap_pct = o$ukb,
        snp_set = set_nm, analysis = "Full_Set", dropped_snp = "None", n_snps = nrow(m),
        beta_mimic = fit_full@Estimate, se = fit_full@StdError,
        effect = if (o$type=="cc") exp(fit_full@Estimate) else fit_full@Estimate,
        ci_low = if (o$type=="cc") exp(fit_full@CILower) else fit_full@CILower,
        ci_high = if (o$type=="cc") exp(fit_full@CIUpper) else fit_full@CIUpper,
        pval = fit_full@Pvalue, mde_80 = calc_mde80(fit_full@StdError, o$type)
      )
      if (set_nm == "Glycemic_Pure_4SNP" && nrow(m) >= 3) {
        ld_loo_df <- slc5a2_ld_loo(m$bx, m$bxse, m$by, m$byse, ld_o$ld, m$rsid)
        for (k in seq_len(nrow(ld_loo_df))) {
          r <- ld_loo_df[k, ]
          loo_rows[[length(loo_rows)+1]] <- tibble(
            outcome = o$name, outcome_type = o$type, neff = o$neff, ukb_overlap_pct = o$ukb,
            snp_set = set_nm, analysis = "Leave_One_Out", dropped_snp = r$dropped, n_snps = r$n_snps,
            beta_mimic = r$beta, se = r$se,
            effect = if (o$type=="cc") r$or else r$beta,
            ci_low = if (o$type=="cc") r$lci else (r$beta - 1.96*r$se),
            ci_high = if (o$type=="cc") r$uci else (r$beta + 1.96*r$se),
            pval = r$pval, mde_80 = calc_mde80(r$se, o$type)
          )
        }
      }
    }
  }
  out_df <- bind_rows(loo_rows)
  fwrite(out_df, file.path(OUT_DIR, "s2_slc5a2_ld_loo_and_ckd_replication.csv"))
  cat("[ITEM 5-S2] Saved SLC5A2 LD-aware LOO & CKDGen rows:", nrow(out_df), "\n")
}

# General correlated/Wald MR runner for Items 3 & 5
run_mr_vec <- function(exp_df, out_dt, mimic_sign, ld_bfile, out_type) {
  if (is.null(exp_df) || is.null(out_dt) || nrow(exp_df)==0 || nrow(out_dt)==0) return(NULL)
  e_sub <- as.data.table(exp_df)[, .(rsid, chr = as.character(chr), pos_grch38 = as.numeric(pos_grch38),
                                     ea1 = effect_allele, oa1 = other_allele, bx = beta * mimic_sign, bxse = se, F_stat = (beta / se)^2)]
  m <- merge(e_sub, out_dt[, .(rsid, ea2 = effect_allele, oa2 = other_allele, by = beta, byse = se)], by = "rsid")
  if (nrow(m) == 0 && all(!is.na(e_sub$pos_grch38))) {
    m <- merge(e_sub, out_dt[, .(chr = as.character(chr), pos_grch38 = as.numeric(pos_grch38),
                                 ea2 = effect_allele, oa2 = other_allele, by = beta, byse = se)],
               by = c("chr", "pos_grch38"))
  }
  if (nrow(m) == 0) return(NULL)
  m[, sgn := fifelse(ea1==ea2 & oa1==oa2, 1, fifelse(ea1==oa2 & oa1==ea2, -1, NA_real_))]
  m <- m[!is.na(sgn)]
  m[, by := by * sgn]
  if (nrow(m) == 0) return(NULL)
  if (nrow(m) == 1) {
    est <- m$by / m$bx; se <- abs(m$byse / m$bx); pv <- 2 * pnorm(-abs(est/se))
    return(tibble(method="Wald ratio", nsnp=1L, mean_F=m$F_stat[1], beta_mimic=est, se=se, pval=pv,
                  effect=if(out_type=="cc") exp(est) else est,
                  ci_low=if(out_type=="cc") exp(est-1.96*se) else est-1.96*se,
                  ci_high=if(out_type=="cc") exp(est+1.96*se) else est+1.96*se,
                  mde_80=calc_mde80(se, out_type)))
  }
  ld_o <- get_signed_ld(m$rsid, m$ea1, ld_bfile)
  if (is.null(ld_o)) return(NULL)
  mc <- m[match(ld_o$snps, m$rsid)]
  inp <- mr_input(bx=mc$bx, bxse=mc$bxse, by=mc$by, byse=mc$byse, correlation=ld_o$ld, snps=mc$rsid)
  fit <- tryCatch(mr_ivw(inp, correl=TRUE), error=function(e) NULL)
  if (is.null(fit)) return(NULL)
  est <- fit@Estimate; se <- fit@StdError
  tibble(method="IVW (correl=TRUE)", nsnp=nrow(mc), mean_F=mean(mc$F_stat), beta_mimic=est, se=se, pval=fit@Pvalue,
         effect=if(out_type=="cc") exp(est) else est,
         ci_low=if(out_type=="cc") exp(fit@CILower) else fit@CILower,
         ci_high=if(out_type=="cc") exp(fit@CIUpper) else fit@CIUpper,
         mde_80=calc_mde80(se, out_type))
}

run_item3_external_replication <- function() {
  cat("\n=== ITEM 3: Running Non-Overlapping Hepatic/Renal Replication & MDE80% ===\n")
  s2_inst <- fread("results/study2_arm1/study2_arm1_instruments.csv")
  mimic_map <- c(GLP1R=-1, GIPR=-1, SLC5A2=-1, IL6R=1, TYK2=1, JAK2=-1, HSD17B13=-1, PNPLA3=-1)
  loci_map <- list(
    GLP1R=c("6",38948562,39191303), GIPR=c("19",45568187,45783724), SLC5A2=c("16",31382535,31590770),
    IL6R=c("1",154305193,154569450), TYK2=c("19",10250528,10480608), JAK2=c("9",4885033,5229948),
    HSD17B13=c("4",87201953,87422948), PNPLA3=c("22",43823761,44064488)
  )
  ext_outs <- list(
    list("Anstee_Biopsy_MASLD", "EUR", "data/presubmission_gwas/Anstee_MASLD_GCST90011885_GRCh38.tsv.gz", "cc", calc_neff("cc",19264,1483,17781), 0),
    list("FinnGenR13_Cirrhosis_Broad", "EUR", "data/presubmission_gwas/FinnGenR13_Cirrhosis_GRCh38.tsv.gz", "cc", calc_neff("cc",500186,6090,494096), 0),
    list("LiverFat_MRIPDFF_UKB", "EUR", "data/presubmission_gwas/LiverFat_MRIPDFF_GCST90566817_GRCh38.tsv.gz", "quant", 27243, 100),
    list("FinnGenR13_CKD", "EUR", "data/presubmission_gwas/FinnGenR13_CKD_GRCh38.tsv.gz", "cc", calc_neff("cc",492013,14402,477611), 0),
    list("Wuttke2019_CKDGen_eGFR", "EUR", "data/presubmission_gwas/Wuttke_CKDGen_eGFR_EA_GCST008059_GRCh38.tsv.gz", "quant", 567460, 0),
    list("GenesHealth_SAS_Creatinine", "SAS", "data/presubmission_gwas/SAS_GH_Creatinine_GCST90448603_GRCh38.tsv.gz", "quant", 38000, 0)
  )
  rows <- list()
  for (tg in names(loci_map)) {
    loc <- loci_map[[tg]]; cc <- loc[1]; ps <- as.numeric(loc[2]); pe <- as.numeric(loc[3])
    for (eo in ext_outs) {
      # Use EUR instruments for EUR and EUR-projected SAS Creatinine, plus SAS de novo where available
      anc_tracks <- if (eo[[2]] == "EUR") "EUR" else c("EUR", "SAS_DENOVO")
      for (an in anc_tracks) {
        for (lds in c("r2_0.001", "r2_0.10")) {
          exp_df <- s2_inst[target == tg & ancestry == an & ld_setting == lds]
          if (nrow(exp_df) == 0) next
          odt <- read_cis_dt(eo[[3]], cc, ps, pe)
          bfile <- if (an == "EUR" && eo[[2]] == "EUR") LD_BFILE$EUR else LD_BFILE$SAS
          fit <- run_mr_vec(exp_df, odt, mimic_map[[tg]], bfile, eo[[4]])
          if (!is.null(fit)) {
            rows[[length(rows)+1]] <- mutate(fit, target=tg, instrument_anc=an, ld_setting=lds,
                                             outcome=eo[[1]], outcome_anc=eo[[2]], outcome_type=eo[[4]],
                                             neff=eo[[5]], ukb_overlap_pct=eo[[6]])
          }
        }
      }
    }
  }
  out_df <- bind_rows(rows)
  fwrite(out_df, file.path(OUT_DIR, "s2_nonoverlapping_hepatic_and_renal_replication.csv"))
  cat("[ITEM 3] Saved external hepatic/renal replication rows:", nrow(out_df), "\n")
}

# ==============================================================================
# MODULE 4: STUDY 3 ERYTHROCYTIC TRIANGULATION VS MAGIC 2hGlu/FG/HbA1c (ITEM 5-S3)
# ==============================================================================
run_item5_s3_magic_triangulation <- function() {
  cat("\n=== ITEM 5-S3: Running TMPRSS6/HFE/G6PD Triangulation vs MAGIC 2hGlu / FG / HbA1c & T2D ===\n")
  s3_inst <- fread("results/study3_arm1/study3_arm1_instruments.csv")
  # Add G6PD EUR HbA1c MAGIC-covered sentinel (rs5945186, chrX:154363125, p=3.89e-16) so 2hGlu/FG chrX triangulation is explicitly tested
  eur_hba1c_g6pd <- read_cis_dt("data/study3/gwas/EUR_HbA1c_PanUKBB_GRCh38.tsv.gz", "X", 154363125, 154363125)
  if (!is.null(eur_hba1c_g6pd) && nrow(eur_hba1c_g6pd) > 0) {
    extra_g6 <- eur_hba1c_g6pd[1][, .(track_id="G6PD_EUR_HbA1c_MAGIC_tag", target="G6PD", ancestry="EUR",
                                      ld_setting="r2_0.001", exposure="HbA1c (EUR G6PD rs5945186)",
                                      rsid=rsid, chr=chr, pos_grch38=pos_grch38, effect_allele=effect_allele,
                                      other_allele=other_allele, eaf=eaf, beta=beta, se=se, pval=pval)]
    s3_inst <- rbindlist(list(s3_inst, extra_g6), use.names = TRUE, fill = TRUE)
  }
  ery_tracks <- unique(s3_inst[target %in% c("TMPRSS6", "HFE", "G6PD"), .(track_id, target, ancestry, ld_setting, exposure)])
  loci_map <- list(TMPRSS6=c("22",36865005,37310890), HFE=c("6",25887226,26298343), G6PD=c("X",154317825,154747584))

  gly_outs <- list(
    list("MAGIC_2hGlu_EUR_NonUKB", "EUR", "data/presubmission_gwas/MAGIC_2hGlu_EUR_GCST90002227_GRCh38.tsv.gz", "quant", 63396, 0),
    list("MAGIC_FG_EUR_NonUKB", "EUR", "data/presubmission_gwas/MAGIC_FG_EUR_GCST90002232_GRCh38.tsv.gz", "quant", 200622, 0),
    list("MAGIC_HbA1c_EUR_NonUKB", "EUR", "data/presubmission_gwas/MAGIC_HbA1c_EUR_GCST90002244_GRCh38.tsv.gz", "quant", 146806, 0),
    list("FinnGenR13_T2D_NonUKB", "EUR", "data/study3/gwas/EUR_T2D_FinnGenR13_GRCh38.tsv.gz", "cc", calc_neff("cc",486019,89727,396292), 0),
    list("PanUKBB_FG_EUR", "EUR", "data/study3/gwas/EUR_FG_PanUKBB_GRCh38.tsv.gz", "quant", 366759, 100),
    list("MAGIC_FG_SAS_NonUKB", "SAS", "data/presubmission_gwas/MAGIC_FG_SAS_GCST90002234_GRCh38.tsv.gz", "quant", 9343, 0),
    list("GenesHealth_RandGlucose_SAS", "SAS", "data/presubmission_gwas/SAS_GH_RandomGlucose_GCST90448611_GRCh38.tsv.gz", "quant", 38000, 0),
    list("GenesHealth_FG_SAS", "SAS", "data/study3/gwas/SAS_GH_FG_GRCh38.tsv.gz", "quant", 38000, 0),
    list("GenesHealth_HbA1c_SAS", "SAS", "data/study3/gwas/SAS_GH_HbA1c_GRCh38.tsv.gz", "quant", 38000, 0),
    list("PanUKBB_T2D_SAS", "SAS", "data/study3/gwas/SAS_PanUKBB_T2D_GRCh38.tsv.gz", "cc", calc_neff("cc",8845,1664,7181), 100)
  )

  rows <- list()
  for (i in seq_len(nrow(ery_tracks))) {
    tr <- ery_tracks$track_id[i]; tg <- ery_tracks$target[i]; an <- ery_tracks$ancestry[i]; lds <- ery_tracks$ld_setting[i]
    exp_df <- s3_inst[track_id == tr & ld_setting == lds]
    loc <- loci_map[[tg]]; cc <- loc[1]; ps <- as.numeric(loc[2]); pe <- as.numeric(loc[3])
    # HbA1c-derived instruments oriented to 1-SD lower HbA1c (-1), MCH-derived oriented to +1 SD higher MCH (+1)
    ms <- if (grepl("HbA1c", tr)) -1 else 1
    mimic_unit <- if (ms == -1) "per 1-SD lower HbA1c (erythrocytic)" else "per 1-SD higher MCH"

    for (go in gly_outs) {
      if (an == "SAS" && go[[2]] == "EUR") next
      odt <- read_cis_dt(go[[3]], cc, ps, pe)
      bfile <- if (go[[2]] == "EUR") LD_BFILE$EUR else LD_BFILE$SAS
      fit <- run_mr_vec(exp_df, odt, ms, bfile, go[[4]])
      if (!is.null(fit)) {
        rows[[length(rows)+1]] <- mutate(fit, track_id=tr, target=tg, instrument_anc=an,
                                         source_mode=ifelse(an=="EUR" & go[[2]]=="SAS", "EUR_projected_in_SAS", ifelse(an=="EUR","EUR_discovery","SAS_de_novo")),
                                         ld_setting=lds, mimic_unit=mimic_unit, outcome=go[[1]],
                                         outcome_anc=go[[2]], outcome_type=go[[4]], neff=go[[5]], ukb_overlap_pct=go[[6]])
      }
    }
  }
  out_df <- bind_rows(rows)
  fwrite(out_df, file.path(OUT_DIR, "s3_erythrocytic_magic_triangulation.csv"))
  cat("[ITEM 5-S3] Saved Study 3 MAGIC glycemic triangulation rows:", nrow(out_df), "\n")
}

# Execute pipeline
build_provenance_table()
run_item1_harmonised_audits()
run_item2_susie_suite()
run_item5_s2_slc5a2_loo()
run_item3_external_replication()
run_item5_s3_magic_triangulation()
cat("\n=== ALL PRESUBMISSION R ANALYSES COMPLETE ===\n")
