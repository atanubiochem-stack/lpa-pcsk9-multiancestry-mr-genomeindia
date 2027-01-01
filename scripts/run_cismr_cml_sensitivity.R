#!/usr/bin/env Rscript
# ==============================================================================
# cisMR-cML Sensitivity & Triangulation Pipeline (Lin & Pan, Nat Commun 2024)
# Companion to Studies 1-3 (Multi-Ancestry Drug-Target MR & GenomeIndia Audit)
#
# Method:
#   1. Extract +/- 500 kb cis-region (or available cis-window) from exposure & outcome GWAS
#   2. Screen to marginally associated candidate SNPs (P <= 1e-3) to prevent
#      out-of-sample 1000G (N~500) LD-mismatch artifacts in high-Z UKB loci, then
#      run GCTA-COJO (--cojo-slct, P < 5e-6) separately on exposure (C_X) and
#      outcome (C_Y) with adaptive collinearity tightening (0.80 -> 0.50 -> 0.30).
#   3. Take balanced union C_X U C_Y deduplicated against cross-trait LD proxies
#      (|r| <= 0.85..0.40, kappa(R) <= 500, cap M <= 18) aligned to reference A1,
#      and transform marginal to conditional effects:
#         beta_X = R^{-1} beta*_X,  Sigma_X = R^{-1} (R * se_X se_X^T) R^{-1}
#         beta_Y = R^{-1} beta*_Y,  Sigma_Y = R^{-1} (R * se_Y se_Y^T) R^{-1}
#   4. Fit cisMR-cML-BIC and cisMR-cML-DP (B = 100 perturbations) via
#      ZhaotongL/cisMRcML using precision matrices (Sig_exp_inv, Sig_out_inv)
#      alongside correlated-IVW GIVW-X (C_X only) benchmark.
#
# Usage:
#   Rscript scripts/run_cismr_cml_sensitivity.R
# Output:
#   results/presubmission_audit/cismr_cml_sensitivity_s1_s2_s3.csv
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(cisMRcML)
  library(MendelianRandomization)
  library(parallel)
})

# ==============================================================================
# 1. PORTABLE TOOL & REFERENCE PANEL RESOLUTION + HYPERPARAMETERS
# ==============================================================================
resolve_gcta <- function() {
  p <- Sys.which("gcta64")
  if (nzchar(p)) return(p)
  cand <- file.path(Sys.getenv("LOCALAPPDATA"), "Programs/gcta/gcta-1.95.1-windows-x86_64/bin/gcta64.exe")
  if (file.exists(cand)) return(cand)
  ""
}

resolve_plink <- function() {
  p <- Sys.which("plink")
  if (nzchar(p)) return(p)
  if (requireNamespace("genetics.binaRies", quietly = TRUE)) {
    return(genetics.binaRies::get_plink_binary())
  }
  ""
}

GCTA_BIN  <- resolve_gcta()
PLINK_BIN <- resolve_plink()
OUT_DIR   <- "results/presubmission_audit"
TMP_DIR   <- file.path(OUT_DIR, "tmp_cismr_cml")
SUB_DIR   <- file.path(TMP_DIR, "ref_sub")

CIS_FLANK_BP    <- 500000L
COJO_MARG_PRE   <- 1e-3      # Blocks out-of-sample 1000G mismatch artifacts (p > 0.001)
COJO_P_THRESH   <- 5e-6      # Lin & Pan (2024) trade-off threshold
COJO_COLLIN_SEQ <- c(0.80, 0.50, 0.30)
MAX_UNION_M     <- 18L       # Keeps 2p-dim BFGS numerically well-conditioned & tractable
MAX_COND_NUM    <- 500.0
NUM_PERT        <- 100L      # B = 100 data perturbations (Lin & Pan 2024)
NUM_STARTS      <- 10L
SEED            <- 42L

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(TMP_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(SUB_DIR, showWarnings = FALSE, recursive = TRUE)

if (!nzchar(GCTA_BIN) || !nzchar(PLINK_BIN)) {
  stop("gcta64 and/or plink not found. Install GCTA and genetics.binaRies / plink.")
}

# ==============================================================================
# 2. TARGET LOCUS DEFINITIONS (GRCh38) & VERIFIED MANIFEST (STUDIES 1-3)
# ==============================================================================
LOCI_GRCH38 <- data.table(
  target = c("LPA", "PCSK9", "GLP1R", "GIPR", "SLC5A2", "PNPLA3", "IL6R", "UGT1A1", "CUBN", "TMPRSS6"),
  chr    = c(6L,    1L,      6L,      19L,    16L,      22L,      1L,     2L,       10L,    22L),
  start  = c(160531483L, 55039447L, 39048781L, 45668221L, 31483123L, 43923805L, 154405193L, 233760270L, 16823967L, 37065436L),
  end    = c(160664259L, 55064852L, 39091303L, 45682099L, 31490769L, 43947582L, 154469450L, 233773300L, 17129517L, 37109716L)
)

ANALYSIS_MANIFEST <- data.table(
  study = c(
    "Study 1", "Study 1", "Study 1", "Study 1", "Study 1",
    "Study 2", "Study 2", "Study 2", "Study 2", "Study 2", "Study 2", "Study 2", "Study 2",
    "Study 3", "Study 3", "Study 3", "Study 3", "Study 3"
  ),
  target = c(
    "LPA", "LPA", "PCSK9", "PCSK9", "LPA",
    "GLP1R", "GIPR", "SLC5A2", "SLC5A2", "PNPLA3", "PNPLA3", "PNPLA3", "IL6R",
    "UGT1A1", "UGT1A1", "UGT1A1", "CUBN", "TMPRSS6"
  ),
  ancestry = c(
    "EUR", "EUR", "EUR", "EUR", "SAS",
    "EUR", "EUR", "EUR", "EUR", "EUR", "EUR", "EUR", "EUR",
    "EUR", "EUR", "EUR", "EUR", "EUR"
  ),
  outcome_label = c(
    "CAD_Aragam2022", "T2D_FinnGenR10_ZeroUKB", "CAD_Aragam2022", "LDLC_GLGC2021_ZeroUKB", "CAD_PanUKBB_CSA",
    "T2D_FinnGenR13_ZeroUKB", "T2D_FinnGenR13_ZeroUKB", "CKD_Wuttke2019_ZeroUKB", "CKD_FinnGenR13_ZeroUKB",
    "MASLD_FinnGenR13_ZeroUKB", "MASLD_AnsteeBiopsy_ZeroUKB", "Cirrhosis_FinnGenR13_ZeroUKB", "RA_Ishigaki2022",
    "Cholelithiasis_EUR", "T2D_FinnGenR13_ZeroUKB", "CAD_Aragam2022", "Homocysteine_GME", "HbA1c_MAGIC_ZeroUKB"
  ),
  outcome_type = c(
    "cc", "cc", "cc", "quant", "cc",
    "cc", "cc", "cc", "cc", "cc", "cc", "cc", "cc",
    "cc", "cc", "cc", "quant", "quant"
  ),
  exp_file = c(
    "data/gwas/GCST90468081_UKB_Lpa_GRCh38.tsv.gz",
    "data/gwas/GCST90468081_UKB_Lpa_GRCh38.tsv.gz",
    "data/gwas/syn51364943_UKBPPP_PCSK9_GRCh38.tsv.gz",
    "data/gwas/syn51364943_UKBPPP_PCSK9_GRCh38.tsv.gz",
    "data/pan_ukbb/PanUKBB_CSA_30790_Lpa_GRCh38.tsv.gz",
    "data/study2/gwas/EUR_HbA1c_PanUKBB_GRCh38.tsv.gz",
    "data/study2/gwas/EUR_HbA1c_PanUKBB_GRCh38.tsv.gz",
    "data/study2/gwas/EUR_HbA1c_PanUKBB_GRCh38.tsv.gz",
    "data/study2/gwas/EUR_HbA1c_PanUKBB_GRCh38.tsv.gz",
    "data/study2/gwas/EUR_ALT_PanUKBB_GRCh38.tsv.gz",
    "data/study2/gwas/EUR_ALT_PanUKBB_GRCh38.tsv.gz",
    "data/study2/gwas/EUR_ALT_PanUKBB_GRCh38.tsv.gz",
    "data/study2/gwas/EUR_IL6R_UKBPPP_GRCh38.tsv.gz",
    "data/study3/gwas/EUR_TotalBilirubin_PMID33441150_GRCh38.tsv.gz",
    "data/study3/gwas/EUR_TotalBilirubin_PMID33441150_GRCh38.tsv.gz",
    "data/study3/gwas/EUR_TotalBilirubin_PMID33441150_GRCh38.tsv.gz",
    "data/study3/gwas/EUR_VitaminB12_GCST90012772_GRCh38.tsv.gz",
    "data/study3/gwas/EUR_MCH_PanUKBB_GRCh38.tsv.gz"
  ),
  out_file = c(
    "data/gwas/GCST90132314_Aragam2022_CAD_GRCh38.tsv.gz",
    "data/gwas/finngen_R10_T2D_GRCh38.tsv.gz",
    "data/gwas/GCST90132314_Aragam2022_CAD_GRCh38.tsv.gz",
    "data/gwas/GCST90239658_GLGC2021_LDLC_GRCh38.tsv.gz",
    "data/pan_ukbb/PanUKBB_CSA_411.4_CAD_GRCh38.tsv.gz",
    "data/study2/gwas/EUR_T2D_FinnGenR13_GRCh38.tsv.gz",
    "data/study2/gwas/EUR_T2D_FinnGenR13_GRCh38.tsv.gz",
    "data/study2/gwas/EUR_CKD_Wuttke2019_GRCh38.tsv.gz",
    "data/presubmission_gwas/FinnGenR13_CKD_GRCh38.tsv.gz",
    "data/study2/gwas/EUR_MASLD_FinnGenR13_GRCh38.tsv.gz",
    "data/presubmission_gwas/Anstee_MASLD_GCST90011885_GRCh38.tsv.gz",
    "data/presubmission_gwas/FinnGenR13_Cirrhosis_GRCh38.tsv.gz",
    "data/study2/gwas/EUR_RA_Ishigaki2022_GRCh38.tsv.gz",
    "data/study3/gwas/EUR_Cholelithiasis_FinnGenR13_GRCh38.tsv.gz",
    "data/study3/gwas/EUR_T2D_FinnGenR13_GRCh38.tsv.gz",
    "data/study3/gwas/EUR_CAD_Aragam2022_GRCh38.tsv.gz",
    "data/study3/gwas/GME_Homocysteine_GCST90013346_GRCh38.tsv.gz",
    "data/presubmission_gwas/MAGIC_HbA1c_EUR_GCST90002244_GRCh38.tsv.gz"
  ),
  n_exp = c(
    394642, 394642, 34090, 34090, 7400,
    400825, 400825, 400825, 400825, 400822, 400822, 400822, 34557,
    56577, 56577, 56577, 19415, 407992
  ),
  n_out = c(
    613021, 218000, 613021, 1320016, 3616,
    292648, 292648, 100370, 55922, 15648, 5475, 24063, 68838,
    185876, 292648, 613021, 5727, 146806
  ),
  ukb_overlap_pct = c(
    35, 0, 35, 0, 100,
    0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0
  ),
  sign_flip = c(
    -1, -1, -1, -1, -1,
    -1, -1, -1, -1, -1, -1, -1, 1,
     1,  1,  1, -1, -1
  ),
  cis_flank_bp = c(
    500000L, 500000L, 500000L, 500000L, 500000L,
    500000L, 100000L, 500000L, 500000L, 100000L, 100000L, 100000L, 500000L,
    500000L, 500000L, 500000L, 500000L, 500000L
  )
)

# Resolve or construct compact target-locus PLINK panels (1000G v3, rsID-matched)
prepare_ref_panel <- function(anc) {
  custom_p <- sprintf("data/ref_panels/1000G_%s_GRCh38", anc)
  if (file.exists(paste0(custom_p, ".bed"))) return(custom_p)
  sub_p <- file.path(SUB_DIR, anc)
  if (file.exists(paste0(sub_p, ".bed"))) return(sub_p)
  full_p <- file.path("data/ld_ref", anc)
  if (!file.exists(paste0(full_p, ".bed"))) {
    stop("Missing PLINK LD panel for ancestry: ", anc)
  }
  snplist <- file.path(SUB_DIR, "all_target_snps.txt")
  if (!file.exists(snplist)) {
    all_rs <- character()
    for (f in unique(c(ANALYSIS_MANIFEST$exp_file, ANALYSIS_MANIFEST$out_file))) {
      if (file.exists(f)) {
        dt <- fread(f, select = 1L, showProgress = FALSE)
        rs <- as.character(dt[[1]])
        all_rs <- unique(c(all_rs, rs[startsWith(rs, "rs")]))
      }
    }
    writeLines(all_rs, snplist)
  }
  system2(PLINK_BIN, c("--bfile", full_p, "--extract", snplist, "--keep-allele-order", "--make-bed", "--out", sub_p),
          stdout = FALSE, stderr = FALSE)
  if (!file.exists(paste0(sub_p, ".bed"))) stop("Failed to create subset LD panel for ", anc)
  sub_p
}

REF_BFILE_EUR <- prepare_ref_panel("EUR")
REF_BFILE_SAS <- prepare_ref_panel("SAS")

# ==============================================================================
# 3. HELPER FUNCTIONS: STANDARDISE GWAS COLUMNS, COJO, LD MATRIX & cisMR-cML
# ==============================================================================
read_cis_gwas <- function(path, target_chr, pos_min, pos_max, default_n) {
  if (!file.exists(path)) return(NULL)
  dt <- fread(path, showProgress = FALSE)
  setnames(dt, tolower(names(dt)))

  pick_col <- function(cands) {
    hit <- intersect(cands, names(dt))
    if (length(hit) == 0) NA_character_ else hit[1]
  }
  c_snp  <- pick_col(c("snp", "rsid", "rsids", "variant_id", "markername"))
  c_chr  <- pick_col(c("chr", "chromosome", "#chrom", "chrom"))
  c_pos  <- pick_col(c("pos_grch38", "pos", "bp", "base_pair_location", "position"))
  c_ea   <- pick_col(c("effect_allele", "a1", "alt", "ea"))
  c_oa   <- pick_col(c("other_allele", "a2", "ref", "oa", "nea"))
  c_eaf  <- pick_col(c("eaf", "af_alt", "freq", "effect_allele_frequency", "af"))
  c_beta <- pick_col(c("beta", "b", "effect"))
  c_se   <- pick_col(c("se", "standard_error", "sebeta"))
  c_p    <- pick_col(c("pval", "p", "p_value", "p.value"))
  c_n    <- pick_col(c("n", "n_total", "neff", "n_eff"))

  req <- c(c_snp, c_chr, c_pos, c_ea, c_oa, c_beta, c_se, c_p)
  if (any(is.na(req))) stop(sprintf("Missing required columns in %s", path))

  out <- data.table(
    SNP  = as.character(dt[[c_snp]]),
    CHR  = suppressWarnings(as.integer(gsub("^chr", "", as.character(dt[[c_chr]]), ignore.case = TRUE))),
    POS  = suppressWarnings(as.integer(dt[[c_pos]])),
    A1   = toupper(as.character(dt[[c_ea]])),
    A2   = toupper(as.character(dt[[c_oa]])),
    freq = if (!is.na(c_eaf)) suppressWarnings(as.numeric(dt[[c_eaf]])) else NA_real_,
    b    = suppressWarnings(as.numeric(dt[[c_beta]])),
    se   = suppressWarnings(as.numeric(dt[[c_se]])),
    p    = suppressWarnings(as.numeric(dt[[c_p]])),
    N    = if (!is.na(c_n)) suppressWarnings(as.numeric(dt[[c_n]])) else default_n
  )
  out <- out[CHR == target_chr & POS >= pos_min & POS <= pos_max &
               startsWith(SNP, "rs") & is.finite(b) & is.finite(se) & se > 0 & is.finite(p)]
  out[p <= 0, p := 1e-300]
  out <- out[nchar(A1) == 1 & nchar(A2) == 1]
  out <- out[is.na(freq) | (freq > 0.01 & freq < 0.99)]
  out[!duplicated(SNP)]
}

run_gcta_cojo_adaptive <- function(ma_dt, ref_bfile, prefix,
                                   p_thresh = COJO_P_THRESH,
                                   marg_pre = COJO_MARG_PRE,
                                   collin_seq = COJO_COLLIN_SEQ,
                                   max_keep = MAX_UNION_M) {
  sub_dt <- ma_dt[p <= marg_pre]
  if (nrow(sub_dt) == 0L) return(list(jma = data.table(), col_used = collin_seq[1]))
  last_jma <- data.table()
  col_used <- collin_seq[1]
  for (col in collin_seq) {
    col_used <- col
    fwrite(sub_dt[, .(SNP, A1, A2, freq, b, se, p, N)], paste0(prefix, ".ma"), sep = "\t", quote = FALSE)
    jma_file <- paste0(prefix, ".jma.cojo")
    unlink(jma_file)
    system2(
      GCTA_BIN,
      c("--bfile", ref_bfile,
        "--cojo-file", paste0(prefix, ".ma"),
        "--cojo-slct",
        "--cojo-p", sprintf("%g", p_thresh),
        "--cojo-collinear", sprintf("%g", col),
        "--out", prefix),
      stdout = FALSE, stderr = FALSE
    )
    if (!file.exists(jma_file)) {
      return(list(jma = data.table(), col_used = col))
    }
    last_jma <- fread(jma_file, showProgress = FALSE)
    if (nrow(last_jma) <= max_keep) {
      return(list(jma = last_jma, col_used = col))
    }
  }
  list(jma = last_jma[order(pJ, p)], col_used = col_used)
}

prune_union_and_ld <- function(jx, jy, ref_bfile, prefix, max_m = MAX_UNION_M, max_cond = MAX_COND_NUM) {
  cx <- if (nrow(jx) > 0L) as.character(jx[order(pJ, p)]$SNP) else character(0)
  cy <- if (nrow(jy) > 0L) as.character(jy[order(pJ, p)]$SNP) else character(0)
  cu <- unique(c(cx, cy))
  if (length(cu) < 3L) return(NULL)

  snp_file <- paste0(prefix, ".snplist")
  writeLines(cu, snp_file)
  system2(
    PLINK_BIN,
    c("--bfile", ref_bfile, "--extract", snp_file, "--keep-allele-order",
      "--r", "square", "--make-just-bim", "--out", prefix),
    stdout = FALSE, stderr = FALSE
  )
  ld_file  <- paste0(prefix, ".ld")
  bim_file <- paste0(prefix, ".bim")
  if (!file.exists(ld_file) || !file.exists(bim_file)) return(NULL)

  bim <- fread(bim_file, header = FALSE, col.names = c("CHR", "SNP", "CM", "BP", "A1_ref", "A2_ref"))
  R   <- as.matrix(fread(ld_file, header = FALSE))
  rownames(R) <- bim$SNP
  colnames(R) <- bim$SNP

  # Interleave strongest C_X and C_Y signals so both traits remain represented inside M <= max_m
  cx <- intersect(cx, bim$SNP)
  cy <- intersect(setdiff(cy, cx), bim$SNP)
  cands <- character(0)
  nx <- length(cx); ny <- length(cy)
  for (k in seq_len(max(nx, ny))) {
    if (k <= nx) cands <- c(cands, cx[k])
    if (k <= ny) cands <- c(cands, cy[k])
  }

  best_kept <- character(0)
  for (r_cut in c(0.85, 0.70, 0.55, 0.40)) {
    kept <- character(0)
    for (s in cands) {
      if (length(kept) == 0L) {
        kept <- c(kept, s)
        next
      }
      if (max(abs(R[kept, s])) > r_cut) next
      cand_R <- R[c(kept, s), c(kept, s), drop = FALSE]
      if (!is.finite(kappa(cand_R)) || kappa(cand_R) > max_cond) next
      kept <- c(kept, s)
      if (length(kept) >= max_m) break
    }
    if (length(kept) >= 3L && kappa(R[kept, kept, drop = FALSE]) <= max_cond) {
      best_kept <- kept
      break
    }
  }
  if (length(best_kept) < 3L) return(NULL)
  list(
    kept = best_kept,
    R    = R[best_kept, best_kept, drop = FALSE],
    bim  = bim[match(best_kept, SNP)]
  )
}

harmonise_to_ref <- function(df, bim) {
  m <- merge(bim[, .(SNP, A1_ref, A2_ref)], df, by = "SNP", sort = FALSE)
  m[, flip := ifelse(A1 == A1_ref & A2 == A2_ref,  1,
              ifelse(A1 == A2_ref & A2 == A1_ref, -1, NA_real_))]
  m <- m[!is.na(flip)]
  m[, b_aligned := b * flip]
  m
}

run_one_pair <- function(row_i) {
  st       <- row_i$study
  tgt      <- row_i$target
  anc      <- row_i$ancestry
  outl     <- row_i$outcome_label
  flank_bp <- if ("cis_flank_bp" %in% names(row_i)) as.integer(row_i$cis_flank_bp) else CIS_FLANK_BP
  loc      <- LOCI_GRCH38[target == tgt]
  ref      <- if (anc == "EUR") REF_BFILE_EUR else REF_BFILE_SAS
  tag      <- paste(gsub(" ", "", st), tgt, anc, outl, sep = "_")

  base_res <- data.table(
    study = st, target = tgt, ancestry = anc, outcome = outl,
    cis_flank_kb = as.integer(flank_bp / 1000L),
    ukb_overlap_pct = row_i$ukb_overlap_pct,
    n_cx = NA_integer_, n_cy = NA_integer_, n_union_m = NA_integer_,
    ld_cond_num = NA_real_,
    cml_bic_theta = NA_real_, cml_bic_se = NA_real_, cml_bic_p = NA_real_,
    cml_bic_k_invalid = NA_integer_, cml_bic_invalid_snps = NA_character_,
    cml_dp_theta = NA_real_, cml_dp_se = NA_real_, cml_dp_p = NA_real_,
    cml_dp_effect = NA_real_, cml_dp_ci_low = NA_real_, cml_dp_ci_high = NA_real_,
    givw_x_theta = NA_real_, givw_x_se = NA_real_, givw_x_p = NA_real_,
    status_note = "",
    cojo_collinear_used = NA_character_,
    cml_bic_effect = NA_real_, cml_bic_ci_low = NA_real_, cml_bic_ci_high = NA_real_,
    n_exp_used = row_i$n_exp, n_out_used = row_i$n_out
  )

  exp_dt <- read_cis_gwas(row_i$exp_file, loc$chr, loc$start - flank_bp, loc$end + flank_bp, row_i$n_exp)
  out_dt <- read_cis_gwas(row_i$out_file, loc$chr, loc$start - flank_bp, loc$end + flank_bp, row_i$n_out)
  if (is.null(exp_dt) || is.null(out_dt)) {
    base_res$status_note <- "GWAS file not found at configured path"
    return(base_res)
  }

  common_snps <- intersect(exp_dt$SNP, out_dt$SNP)
  exp_dt <- exp_dt[SNP %in% common_snps]
  out_dt <- out_dt[SNP %in% common_snps]

  # Backfill missing outcome/exposure EAFs (e.g. Anstee MASLD, Ishigaki RA) before COJO
  if (any(is.na(out_dt$freq))) {
    em <- exp_dt[, .(SNP, eA1 = A1, eA2 = A2, efreq = freq)]
    out_dt <- merge(out_dt, em, by = "SNP", all.x = TRUE)
    out_dt[is.na(freq) & A1 == eA1, freq := efreq]
    out_dt[is.na(freq) & A1 == eA2, freq := 1 - efreq]
    out_dt[, c("eA1", "eA2", "efreq") := NULL]
  }
  exp_dt <- exp_dt[!is.na(freq) & freq > 0.01 & freq < 0.99]
  out_dt <- out_dt[!is.na(freq) & freq > 0.01 & freq < 0.99]
  common2 <- intersect(exp_dt$SNP, out_dt$SNP)
  exp_dt <- exp_dt[SNP %in% common2]
  out_dt <- out_dt[SNP %in% common2]
  if (length(common2) < 10L) {
    base_res$status_note <- "Skipped: <10 common SNPs in cis window"
    return(base_res)
  }

  rx <- run_gcta_cojo_adaptive(exp_dt, ref, file.path(TMP_DIR, paste0(tag, "_exp")))
  ry <- run_gcta_cojo_adaptive(out_dt, ref, file.path(TMP_DIR, paste0(tag, "_out")))
  base_res$cojo_collinear_used <- sprintf("exp=%.2f;out=%.2f", rx$col_used, ry$col_used)

  cx_all <- as.character(rx$jma$SNP)
  cy_all <- as.character(ry$jma$SNP)
  cu_all <- unique(c(cx_all, cy_all))

  if (length(cx_all) < 3L || length(cu_all) < 3L) {
    base_res$n_cx <- length(cx_all)
    base_res$n_cy <- length(cy_all)
    base_res$n_union_m <- length(cu_all)
    base_res$status_note <- sprintf("Skipped: |C_X|=%d, |C_X U C_Y|=%d (<3 minimum for cisMR-cML)", length(cx_all), length(cu_all))
    return(base_res)
  }

  ld_obj <- prune_union_and_ld(rx$jma, ry$jma, ref, file.path(TMP_DIR, paste0(tag, "_ld")))
  if (is.null(ld_obj)) {
    base_res$n_cx <- length(cx_all)
    base_res$n_cy <- length(cy_all)
    base_res$n_union_m <- length(cu_all)
    base_res$status_note <- "PLINK LD computation or union conditioning failed"
    return(base_res)
  }

  exp_h <- harmonise_to_ref(exp_dt, ld_obj$bim)
  out_h <- harmonise_to_ref(out_dt, ld_obj$bim)
  keep  <- intersect(ld_obj$kept, intersect(exp_h$SNP, out_h$SNP))
  if (length(keep) < 3L) {
    base_res$status_note <- "Fewer than 3 SNPs after allele harmonisation to reference panel"
    return(base_res)
  }

  exp_h <- exp_h[match(keep, SNP)]
  out_h <- out_h[match(keep, SNP)]
  R     <- ld_obj$R[keep, keep, drop = FALSE]
  R     <- 0.5 * (R + t(R)); diag(R) <- 1

  cond_r <- kappa(R)
  base_res$n_cx <- sum(keep %in% cx_all)
  base_res$n_cy <- sum(keep %in% cy_all)
  base_res$n_union_m <- length(keep)
  base_res$ld_cond_num <- cond_r
  if (!is.finite(cond_r) || cond_r > MAX_COND_NUM) {
    base_res$status_note <- sprintf("Unstable LD matrix (kappa=%.1f > %.0f)", cond_r, MAX_COND_NUM)
    return(base_res)
  }

  bX_m  <- exp_h$b_aligned * row_i$sign_flip
  seX_m <- exp_h$se
  bY_m  <- out_h$b_aligned
  seY_m <- out_h$se

  # Benchmark correlated-IVW (GIVW-X on retained C_X SNPs) first to guide starting box
  cx_idx <- which(keep %in% cx_all)
  givw_est <- 0
  if (length(cx_idx) >= 2L) {
    mr_in <- tryCatch(
      MendelianRandomization::mr_input(
        bx = bX_m[cx_idx], bxse = seX_m[cx_idx],
        by = bY_m[cx_idx], byse = seY_m[cx_idx],
        correlation = R[cx_idx, cx_idx, drop = FALSE]
      ),
      error = function(e) NULL
    )
    if (!is.null(mr_in)) {
      g_fit <- tryCatch(MendelianRandomization::mr_ivw(mr_in, correl = TRUE), error = function(e) NULL)
      if (!is.null(g_fit)) {
        givw_est <- g_fit@Estimate
        base_res$givw_x_theta <- g_fit@Estimate
        base_res$givw_x_se    <- g_fit@StdError
        base_res$givw_x_p     <- g_fit@Pvalue
      }
    }
  }

  # Transform marginal estimates to conditional estimates and compute precision matrices
  R_inv   <- solve(R)
  Omega_X <- R * (seX_m %o% seX_m)
  Omega_Y <- R * (seY_m %o% seY_m)

  beta_X  <- as.numeric(R_inv %*% bX_m)
  beta_Y  <- as.numeric(R_inv %*% bY_m)
  Sigma_X <- 0.5 * (R_inv %*% Omega_X %*% R_inv + t(R_inv %*% Omega_X %*% R_inv))
  Sigma_Y <- 0.5 * (R_inv %*% Omega_Y %*% R_inv + t(R_inv %*% Omega_Y %*% R_inv))

  Sig_X_inv <- tryCatch(solve(Sigma_X), error = function(e) NULL)
  Sig_Y_inv <- tryCatch(solve(Sigma_Y), error = function(e) NULL)
  if (is.null(Sig_X_inv) || is.null(Sig_Y_inv)) {
    base_res$status_note <- "Singular covariance matrix Sigma_X or Sigma_Y"
    return(base_res)
  }
  Sig_X_inv <- 0.5 * (Sig_X_inv + t(Sig_X_inv))
  Sig_Y_inv <- 0.5 * (Sig_Y_inv + t(Sig_Y_inv))

  rng_half  <- max(1.5, min(8.0, 1.5 * ceiling(abs(givw_est))))
  pert_rs   <- if (length(keep) <= 14L) 2L else 0L
  set.seed(SEED)
  n_min <- min(row_i$n_exp, row_i$n_out)
  fit <- tryCatch(
    cisMRcML::cismr_cML_DP(
      b_exp             = beta_X,
      b_out             = beta_Y,
      Sig_exp_inv       = Sig_X_inv,
      Sig_out_inv       = Sig_Y_inv,
      K_vec             = 0:(length(keep) - 2L),
      random_start      = NUM_STARTS,
      random_start_pert = pert_rs,
      maxit             = 200L,
      num_pert          = NUM_PERT,
      random_seed       = SEED,
      min_theta_range   = -rng_half,
      max_theta_range   =  rng_half,
      n                 = n_min
    ),
    error = function(e) e
  )

  if (inherits(fit, "error")) {
    base_res$status_note <- paste("cisMR-cML error:", conditionMessage(fit))
    return(base_res)
  }

  inv_idx  <- fit$BIC_invalid
  inv_snps <- if (length(inv_idx) > 0L) paste(keep[inv_idx], collapse = ";") else "None"

  base_res$cml_bic_theta        <- fit$BIC_theta
  base_res$cml_bic_se           <- fit$BIC_se
  base_res$cml_bic_p            <- fit$BIC_p
  base_res$cml_bic_k_invalid    <- length(inv_idx)
  base_res$cml_bic_invalid_snps <- inv_snps

  base_res$cml_dp_theta         <- fit$BIC_DP_theta
  base_res$cml_dp_se            <- fit$BIC_DP_se
  base_res$cml_dp_p             <- fit$BIC_DP_p

  fmt_ci <- function(th, se, tp) {
    if (is.na(th) || is.na(se)) return(c(NA_real_, NA_real_, NA_real_))
    if (tp == "cc") c(exp(th), exp(th - 1.96 * se), exp(th + 1.96 * se))
    else c(th, th - 1.96 * se, th + 1.96 * se)
  }
  b_ci <- fmt_ci(fit$BIC_theta, fit$BIC_se, row_i$outcome_type)
  d_ci <- fmt_ci(fit$BIC_DP_theta, fit$BIC_DP_se, row_i$outcome_type)
  base_res$cml_bic_effect  <- b_ci[1]; base_res$cml_bic_ci_low <- b_ci[2]; base_res$cml_bic_ci_high <- b_ci[3]
  base_res$cml_dp_effect   <- d_ci[1]; base_res$cml_dp_ci_low  <- d_ci[2]; base_res$cml_dp_ci_high  <- d_ci[3]

  notes <- character(0)
  if (row_i$ukb_overlap_pct > 0) notes <- c(notes, sprintf("UKB overlap ~%d%% caveat", row_i$ukb_overlap_pct))
  else notes <- c(notes, "zero-UKB independent two-sample")
  if (length(inv_idx) > (length(keep) / 2)) {
    notes <- c(notes, sprintf("plurality_caveat: k_invalid=%d > m/2=%d; check BIC vs DP bimodality", length(inv_idx), floor(length(keep)/2)))
  }
  base_res$status_note <- paste("OK:", paste(notes, collapse = "; "))
  base_res
}

# ==============================================================================
# 4. RUN ALL ELIGIBLE PAIRS (PARALLEL ACROSS WORKERS) & EXPORT AUDIT CSV
# ==============================================================================
args <- commandArgs(trailingOnly = TRUE)
target_arg <- grep("^--targets=", args, value = TRUE)
filter_targets <- if (length(target_arg) > 0L) {
  strsplit(sub("^--targets=", "", target_arg[1]), ",", fixed = TRUE)[[1]]
} else character(0)
run_manifest <- if (length(filter_targets) > 0L) ANALYSIS_MANIFEST[target %in% filter_targets] else ANALYSIS_MANIFEST
if (nrow(run_manifest) == 0L) stop("No matching targets found for --targets")

n_pairs <- nrow(run_manifest)
n_workers <- max(1L, min(4L, parallel::detectCores(logical = FALSE) - 1L, n_pairs))
cat(sprintf("Starting cisMR-cML sensitivity pipeline across %d pair(s) using %d worker(s)...\n", n_pairs, n_workers))
flush.console()

t_start <- proc.time()[3]
if (n_workers > 1L) {
  cl <- parallel::makeCluster(n_workers)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterExport(
    cl,
    c("GCTA_BIN", "PLINK_BIN", "REF_BFILE_EUR", "REF_BFILE_SAS", "TMP_DIR",
      "CIS_FLANK_BP", "COJO_MARG_PRE", "COJO_P_THRESH", "COJO_COLLIN_SEQ",
      "MAX_UNION_M", "MAX_COND_NUM", "NUM_PERT", "NUM_STARTS", "SEED",
      "LOCI_GRCH38", "run_manifest", "read_cis_gwas",
      "run_gcta_cojo_adaptive", "prune_union_and_ld", "harmonise_to_ref", "run_one_pair"),
    envir = environment()
  )
  parallel::clusterEvalQ(cl, {
    suppressPackageStartupMessages({
      library(data.table); library(dplyr); library(cisMRcML); library(MendelianRandomization)
    })
  })
  res_list <- parallel::parLapplyLB(cl, seq_len(n_pairs), function(i) run_one_pair(run_manifest[i]))
} else {
  res_list <- lapply(seq_len(n_pairs), function(i) {
    r <- run_manifest[i]
    cat(sprintf("[%02d/%02d] %s | %s (%s) -> %s ... ", i, n_pairs, r$study, r$target, r$ancestry, r$outcome_label))
    out <- run_one_pair(r)
    cat(out$status_note, "\n"); flush.console()
    out
  })
}

new_dt <- rbindlist(res_list, fill = TRUE)
out_csv <- file.path(OUT_DIR, "cismr_cml_sensitivity_s1_s2_s3.csv")
if (length(filter_targets) > 0L && file.exists(out_csv)) {
  prev_dt <- fread(out_csv, showProgress = FALSE)
  if (!("cis_flank_kb" %in% names(prev_dt))) {
    prev_dt[, cis_flank_kb := as.integer(CIS_FLANK_BP / 1000L)]
  }
  prev_dt <- prev_dt[!(target %in% filter_targets)]
  final_dt <- rbindlist(list(prev_dt, new_dt), use.names = TRUE, fill = TRUE)
  ord_key <- ANALYSIS_MANIFEST[, .(study, target, ancestry, outcome = outcome_label, ord_idx = .I)]
  final_dt <- merge(final_dt, ord_key, by = c("study", "target", "ancestry", "outcome"), all.x = TRUE, sort = FALSE)
  setorder(final_dt, ord_idx)
  final_dt[, ord_idx := NULL]
  setcolorder(final_dt, names(new_dt))
} else {
  final_dt <- new_dt
}
for (i in seq_len(nrow(new_dt))) {
  r <- new_dt[i]
  cat(sprintf("[%02d/%02d] %-7s | %-7s (%s, +/-%dkb) -> %-26s | cx=%2d cy=%2d m=%2d kap=%5.1f | DP=%.4f (p=%.3g) BIC=%.4f (k_inv=%d) | %s\n",
              i, nrow(new_dt), r$study, r$target, r$ancestry, r$cis_flank_kb, r$outcome,
              ifelse(is.na(r$n_cx), 0L, r$n_cx), ifelse(is.na(r$n_cy), 0L, r$n_cy),
              ifelse(is.na(r$n_union_m), 0L, r$n_union_m),
              ifelse(is.na(r$ld_cond_num), NA_real_, r$ld_cond_num),
              ifelse(is.na(r$cml_dp_theta), NA_real_, r$cml_dp_theta),
              ifelse(is.na(r$cml_dp_p), NA_real_, r$cml_dp_p),
              ifelse(is.na(r$cml_bic_theta), NA_real_, r$cml_bic_theta),
              ifelse(is.na(r$cml_bic_k_invalid), 0L, r$cml_bic_k_invalid),
              r$status_note))
}

fwrite(final_dt, out_csv)
cat(sprintf("\nSaved cisMR-cML sensitivity results (%d rows) in %.1fs to: %s\n",
            nrow(final_dt), proc.time()[3] - t_start, out_csv))
