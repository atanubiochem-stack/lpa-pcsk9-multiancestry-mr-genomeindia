#!/usr/bin/env Rscript
# ==============================================================================
# Arm 1: Drug-Target Mendelian Randomisation & Bayesian Colocalisation Pipeline
# Targets:   LPA (Lipoprotein(a)) and PCSK9 (benchmark comparator)
# Outcomes:  Coronary Artery Disease (GCST90132314), Ischaemic Stroke (GCST90104540),
#            Type 2 Diabetes (finngen_R10_T2D), and LDL-C positive control (GCST90239658)
# Handoff:   Exports harmonised cis-instruments and coloc 95% credible sets (GRCh38)
#            for Arm 2 GenomeIndia (9768GI_SummaryStats / GI-DB) translational audit.
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(purrr)
  library(tibble)
  library(TwoSampleMR)
  library(MendelianRandomization)
  library(coloc)
  library(ieugwasr)
  library(ggplot2)
})

# ==============================================================================
# 1. CONFIGURATION
# ==============================================================================
CONFIG <- list(
  # Output directory
  out_dir = "results/arm1_mr",

  # Local PLINK binary and 1000 Genomes EUR LD reference panel (GRCh38 or matched rsIDs)
  # Download 1000G EUR reference from: http://fileserve.mrcieu.ac.uk/ld/1kg.v3.tgz
  plink_bin = genetics.binaRies::get_plink_binary(),
  ld_bfile  = "data/ld_ref/EUR",

  # Cis-windows on GRCh38 (+/- 200 kb around canonical gene coordinates)
  targets = list(
    LPA = list(
      gene          = "LPA",
      chr           = 6L,
      start         = 160531482L - 200000L,
      end           = 160664275L + 200000L,
      exposure_name = "Plasma Lipoprotein(a) lowering",
      exposure_file = "data/gwas/GCST90468081_UKB_Lpa_GRCh38.tsv.gz",
      exposure_n    = 394642L,
      sd_unit       = 1.0 # Set to trait SD if raw beta is not already in SD units
    ),
    PCSK9 = list(
      gene          = "PCSK9",
      chr           = 1L,
      start         = 55039447L - 200000L,
      end           = 55064852L + 200000L,
      exposure_name = "Plasma PCSK9 lowering",
      exposure_file = "data/gwas/syn51364943_UKBPPP_PCSK9_GRCh38.tsv.gz",
      exposure_n    = 34090L, # European discovery N in syn51468818 (full multi-ancestry UKB-PPP N = 54,219)
      sd_unit       = 1.0
    )
  ),

  # Outcome GWAS summary statistics (standardized column names expected; see col_map below)
  outcomes = list(
    CAD = list(
      id      = "GCST90132314",
      name    = "Coronary Artery Disease",
      file    = "data/gwas/GCST90132314_Aragam2022_CAD_GRCh38.tsv.gz",
      type    = "cc",
      ncase   = 181522L,
      ncontrol = 984168L
    ),
    AIS = list(
      id      = "GCST90104540",
      name    = "Ischaemic Stroke",
      file    = "data/gwas/GCST90104540_GIGASTROKE_AIS_GRCh38.tsv.gz",
      type    = "cc",
      ncase   = 62100L,
      ncontrol = 1234808L
    ),
    T2D = list(
      id      = "finngen_R10_T2D",
      name    = "Type 2 Diabetes (Safety)",
      file    = "data/gwas/finngen_R10_T2D_GRCh38.tsv.gz",
      type    = "cc",
      ncase   = 65085L,
      ncontrol = 335112L
    ),
    LDLC_PosCtrl = list(
      id      = "GCST90239658",
      name    = "LDL Cholesterol (Positive Control)",
      file    = "data/gwas/GCST90239658_GLGC2021_LDLC_GRCh38.tsv.gz",
      type    = "quant",
      nsample = 1320016L
    )
  ),

  # Standardized column names inside preprocessed TSV/GZ files
  # Adjust these keys if your raw GWAS files use different headers
  col_map = list(
    snp           = "rsid",
    chr           = "chr",
    pos           = "pos_grch38",
    effect_allele = "effect_allele",
    other_allele  = "other_allele",
    eaf           = "eaf",
    beta          = "beta",
    se            = "se",
    pval          = "pval"
  ),

  # Instrument & colocalisation thresholds
  p_thresh    = 5e-8,
  f_stat_min  = 10.0,
  maf_min     = 0.005,
  r2_strict   = 0.001, # Primary independent IVW
  r2_corr     = 0.10,  # Secondary LD-matrix-adjusted IVW
  kb_window   = 10000L,
  coloc_p1    = 1e-4,
  coloc_p2    = 1e-4,
  coloc_p12   = 1e-5,
  pph4_thresh = 0.80
)

dir.create(CONFIG$out_dir, recursive = TRUE, showWarnings = FALSE)

# ==============================================================================
# 2. MODULE: DATA LOADING & CIS-REGION EXTRACTION
# ==============================================================================
read_and_filter_cis <- function(file_path, chr_num, start_bp, end_bp, col_map) {
  if (!file.exists(file_path)) {
    stop("Summary statistics file not found: ", file_path)
  }
  dt <- fread(file_path, data.table = TRUE)

  # Rename columns to canonical internal names
  req_cols <- unlist(col_map)
  missing_cols <- setdiff(req_cols, names(dt))
  if (length(missing_cols) > 0) {
    stop("Missing required columns in ", file_path, ": ", paste(missing_cols, collapse = ", "))
  }
  setnames(dt, old = unname(req_cols), new = names(col_map))

  # Filter to cis-window, biallelic SNPs, valid stats
  dt <- dt[
    as.integer(gsub("^chr", "", chr, ignore.case = TRUE)) == chr_num &
      pos >= start_bp & pos <= end_bp &
      !is.na(snp) & snp != "" &
      !is.na(beta) & !is.na(se) & se > 0 & !is.na(pval) &
      nchar(effect_allele) == 1 & nchar(other_allele) == 1
  ]

  # Remove duplicate rsIDs keeping lowest p-value
  setorder(dt, pval)
  dt <- dt[!duplicated(snp)]

  # Standardize allele case and compute MAF + F-statistic
  dt[, `:=`(
    effect_allele = toupper(effect_allele),
    other_allele  = toupper(other_allele),
    maf           = pmin(eaf, 1 - eaf),
    f_stat        = (beta / se)^2
  )]

  return(dt)
}

# ==============================================================================
# 3. MODULE: INSTRUMENT SELECTION & LOCAL LD CLUMPING
# ==============================================================================
select_cis_instruments <- function(cis_dt, target_cfg, r2_thresh, cfg) {
  sig_dt <- cis_dt[
    pval < cfg$p_thresh &
      f_stat > cfg$f_stat_min &
      (is.na(maf) | maf >= cfg$maf_min)
  ]

  if (nrow(sig_dt) == 0) {
    warning("No significant cis-instruments found for ", target_cfg$gene)
    return(NULL)
  }

  # Scale beta to per 1-SD LOWERING of target protein/biomarker (drug inhibition proxy)
  sig_dt[, `:=`(
    beta_inh = -(beta / target_cfg$sd_unit),
    se_inh   = se / target_cfg$sd_unit
  )]

  # Local PLINK clumping via ieugwasr
  clump_input <- tibble(rsid = sig_dt$snp, pval = sig_dt$pval)
  clumped <- ieugwasr::ld_clump(
    dat       = clump_input,
    clump_kb  = cfg$kb_window,
    clump_r2  = r2_thresh,
    clump_p   = 1,
    plink_bin = cfg$plink_bin,
    bfile     = cfg$ld_bfile
  )

  inst_dt <- sig_dt[snp %in% clumped$rsid]

  exp_fmt <- TwoSampleMR::format_data(
    dat               = as.data.frame(inst_dt),
    type              = "exposure",
    snp_col           = "snp",
    beta_col          = "beta_inh",
    se_col            = "se_inh",
    eaf_col           = "eaf",
    effect_allele_col = "effect_allele",
    other_allele_col  = "other_allele",
    pval_col          = "pval",
    chr_col           = "chr",
    pos_col           = "pos"
  )
  exp_fmt$exposure            <- target_cfg$exposure_name
  exp_fmt$id.exposure         <- target_cfg$gene
  exp_fmt$samplesize.exposure <- target_cfg$exposure_n
  exp_fmt$f_stat.exposure     <- inst_dt$f_stat[match(exp_fmt$SNP, inst_dt$snp)]

  return(exp_fmt)
}

# ==============================================================================
# 4. MODULE: HARMONISATION & STEIGER DIRECTIONALITY
# ==============================================================================
harmonise_exposure_outcome <- function(exp_fmt, out_cis_dt, out_cfg) {
  out_sub <- out_cis_dt[snp %in% exp_fmt$SNP]
  if (nrow(out_sub) == 0) return(NULL)

  out_fmt <- TwoSampleMR::format_data(
    dat               = as.data.frame(out_sub),
    type              = "outcome",
    snp_col           = "snp",
    beta_col          = "beta",
    se_col            = "se",
    eaf_col           = "eaf",
    effect_allele_col = "effect_allele",
    other_allele_col  = "other_allele",
    pval_col          = "pval",
    chr_col           = "chr",
    pos_col           = "pos"
  )
  out_fmt$outcome    <- out_cfg$name
  out_fmt$id.outcome <- out_cfg$id

  if (out_cfg$type == "cc") {
    out_fmt$ncase.outcome      <- out_cfg$ncase
    out_fmt$ncontrol.outcome   <- out_cfg$ncontrol
    out_fmt$samplesize.outcome <- out_cfg$ncase + out_cfg$ncontrol
    out_fmt$units.outcome      <- "log odds"
  } else {
    out_fmt$samplesize.outcome <- out_cfg$nsample
    out_fmt$units.outcome      <- "SD"
  }

  # Harmonise (action = 2 drops ambiguous palindromic SNPs with intermediate EAF)
  harm <- TwoSampleMR::harmonise_data(exp_fmt, out_fmt, action = 2)
  harm <- harm[harm$mr_keep, ]
  if (nrow(harm) == 0) return(NULL)

  # Steiger directionality filter (confirms exposure -> outcome direction)
  harm$units.exposure <- "SD"
  steiger <- tryCatch(
    TwoSampleMR::steiger_filtering(harm),
    error = function(e) {
      warning("Steiger filtering skipped: ", conditionMessage(e))
      harm$steiger_dir  <- NA
      harm$steiger_pval <- NA
      harm
    }
  )

  return(steiger)
}

# ==============================================================================
# 5. MODULE: PRIMARY MR, SENSITIVITY & LD-MATRIX-ADJUSTED MR
# ==============================================================================
run_standard_mr <- function(harm_df, out_type) {
  n_snps <- nrow(harm_df)
  methods <- if (n_snps == 1) {
    c("mr_wald_ratio")
  } else if (n_snps == 2) {
    c("mr_ivw")
  } else {
    c("mr_ivw", "mr_weighted_median", "mr_egger_regression")
  }

  res <- TwoSampleMR::mr(harm_df, method_list = methods) %>%
    mutate(
      estimate_scale = if (out_type == "cc") "OR" else "Beta",
      or             = if (out_type == "cc") exp(b) else NA_real_,
      or_lci95       = if (out_type == "cc") exp(b - 1.96 * se) else NA_real_,
      or_uci95       = if (out_type == "cc") exp(b + 1.96 * se) else NA_real_,
      mean_f_stat    = mean(harm_df$f_stat.exposure, na.rm = TRUE)
    )

  # Heterogeneity (Cochran's Q) and MR-Egger intercept
  het <- if (n_snps >= 2) TwoSampleMR::mr_heterogeneity(harm_df) else tibble()
  plt <- if (n_snps >= 3) TwoSampleMR::mr_pleiotropy_test(harm_df) else tibble()
  loo <- if (n_snps >= 3) TwoSampleMR::mr_leaveoneout(harm_df) else tibble()

  list(mr = res, het = het, pleiotropy = plt, loo = loo)
}

run_ld_adjusted_mr <- function(harm_corr, out_type, cfg) {
  if (is.null(harm_corr) || nrow(harm_corr) < 2) return(tibble())

  # Extract signed LD correlation matrix matching harmonised SNPs
  ld_mat <- ieugwasr::ld_matrix(
    variants  = harm_corr$SNP,
    with_alleles = TRUE,
    plink_bin = cfg$plink_bin,
    bfile     = cfg$ld_bfile
  )

  # Align LD matrix orientation to harmonised effect alleles
  ld_names <- rownames(ld_mat)
  ld_snps  <- sub("_.*", "", ld_names)
  ld_a1    <- sub("^[^_]+_([^_]+)_.*$", "\\1", ld_names)

  common_snps <- intersect(harm_corr$SNP, ld_snps)
  if (length(common_snps) < 2) return(tibble())

  harm_sub <- harm_corr[match(common_snps, harm_corr$SNP), ]
  idx      <- match(common_snps, ld_snps)
  ld_sub   <- ld_mat[idx, idx, drop = FALSE]

  # Flip LD matrix sign if reference A1 differs from harmonised effect_allele
  flip_vec <- ifelse(ld_a1[idx] == harm_sub$effect_allele.exposure, 1, -1)
  ld_sub   <- ld_sub * outer(flip_vec, flip_vec)

  mr_in <- MendelianRandomization::mr_input(
    bx    = harm_sub$beta.exposure,
    bxse  = harm_sub$se.exposure,
    by    = harm_sub$beta.outcome,
    byse  = harm_sub$se.outcome,
    corr  = ld_sub,
    snps  = harm_sub$SNP,
    exposure = harm_sub$exposure[1],
    outcome  = harm_sub$outcome[1]
  )

  ivw_corr <- MendelianRandomization::mr_ivw(mr_in, correl = TRUE)

  tibble(
    id.exposure    = harm_sub$id.exposure[1],
    exposure       = harm_sub$exposure[1],
    id.outcome     = harm_sub$id.outcome[1],
    outcome        = harm_sub$outcome[1],
    method         = "LD-adjusted IVW (r2 < 0.10)",
    nsnp           = nrow(harm_sub),
    b              = ivw_corr@Estimate,
    se             = ivw_corr@StdError,
    pval           = ivw_corr@Pvalue,
    estimate_scale = ifelse(out_type == "cc", "OR", "Beta"),
    or             = ifelse(out_type == "cc", exp(ivw_corr@Estimate), NA_real_),
    or_lci95       = ifelse(out_type == "cc", exp(ivw_corr@Estimate - 1.96 * ivw_corr@StdError), NA_real_),
    or_uci95       = ifelse(out_type == "cc", exp(ivw_corr@Estimate + 1.96 * ivw_corr@StdError), NA_real_),
    mean_f_stat    = mean(harm_sub$f_stat.exposure, na.rm = TRUE)
  )
}

# ==============================================================================
# 6. MODULE: BAYESIAN COLOCALISATION (coloc.abf + 95% CREDIBLE SET)
# ==============================================================================
run_cis_coloc <- function(exp_cis_dt, out_cis_dt, target_cfg, out_cfg, cfg) {
  merged <- merge(
    exp_cis_dt[, .(snp, chr, pos, ea_e = effect_allele, oa_e = other_allele,
                   eaf_e = eaf, beta_e = beta, se_e = se)],
    out_cis_dt[, .(snp, ea_o = effect_allele, oa_o = other_allele,
                   eaf_o = eaf, beta_o = beta, se_o = se)],
    by = "snp"
  )

  # Harmonise allele orientation across the full cis-window
  same_dir <- (merged$ea_e == merged$ea_o & merged$oa_e == merged$oa_o)
  flip_dir <- (merged$ea_e == merged$oa_o & merged$oa_e == merged$ea_o)
  merged   <- merged[same_dir | flip_dir]
  merged[ea_e == oa_o & oa_e == ea_o, `:=`(beta_o = -beta_o, eaf_o = 1 - eaf_o)]

  merged <- merged[!is.na(eaf_e) & eaf_e > 0 & eaf_e < 1]
  if (nrow(merged) < 50) return(list(summary = tibble(), credible_set = tibble()))

  d1 <- list(
    snp     = merged$snp,
    beta    = merged$beta_e,
    varbeta = merged$se_e^2,
    MAF     = pmin(merged$eaf_e, 1 - merged$eaf_e),
    N       = target_cfg$exposure_n,
    type    = "quant"
  )

  if (out_cfg$type == "cc") {
    d2 <- list(
      snp     = merged$snp,
      beta    = merged$beta_o,
      varbeta = merged$se_o^2,
      MAF     = pmin(merged$eaf_o, 1 - merged$eaf_o),
      N       = out_cfg$ncase + out_cfg$ncontrol,
      s       = out_cfg$ncase / (out_cfg$ncase + out_cfg$ncontrol),
      type    = "cc"
    )
  } else {
    d2 <- list(
      snp     = merged$snp,
      beta    = merged$beta_o,
      varbeta = merged$se_o^2,
      MAF     = pmin(merged$eaf_o, 1 - merged$eaf_o),
      N       = out_cfg$nsample,
      type    = "quant"
    )
  }

  coloc_res <- coloc::coloc.abf(
    dataset1 = d1,
    dataset2 = d2,
    p1       = cfg$coloc_p1,
    p2       = cfg$coloc_p2,
    p12      = cfg$coloc_p12
  )

  # Extract 95% credible set for H4 (for Arm 2 GenomeIndia lookup)
  res_df <- as_tibble(coloc_res$results) %>%
    arrange(desc(SNP.PP.H4)) %>%
    mutate(cum_pp_h4 = cumsum(SNP.PP.H4))

  cs_idx <- which(res_df$cum_pp_h4 >= 0.95)[1]
  if (is.na(cs_idx)) cs_idx <- nrow(res_df)

  cs_df <- res_df[seq_len(cs_idx), ] %>%
    left_join(
      as_tibble(merged[, .(snp, chr, pos, effect_allele = ea_e, other_allele = oa_e, eaf_eur = eaf_e)]),
      by = "snp"
    ) %>%
    mutate(
      gene    = target_cfg$gene,
      outcome = out_cfg$name,
      pp_h4_region = unname(coloc_res$summary["PP.H4.abf"])
    ) %>%
    select(gene, outcome, snp, chr, pos, effect_allele, other_allele, eaf_eur, SNP.PP.H4, cum_pp_h4, pp_h4_region)

  sum_row <- tibble(
    gene     = target_cfg$gene,
    outcome  = out_cfg$name,
    nsnps    = unname(coloc_res$summary["nsnps"]),
    PP.H0    = unname(coloc_res$summary["PP.H0.abf"]),
    PP.H1    = unname(coloc_res$summary["PP.H1.abf"]),
    PP.H2    = unname(coloc_res$summary["PP.H2.abf"]),
    PP.H3    = unname(coloc_res$summary["PP.H3.abf"]),
    PP.H4    = unname(coloc_res$summary["PP.H4.abf"]),
    coloc_pass = unname(coloc_res$summary["PP.H4.abf"]) >= cfg$pph4_thresh,
    top_snp  = res_df$snp[1],
    top_snp_pph4 = res_df$SNP.PP.H4[1]
  )

  list(summary = sum_row, credible_set = cs_df)
}

# ==============================================================================
# 7. MODULE: FOREST PLOT VISUALIZATION
# ==============================================================================
plot_mr_forest <- function(mr_all, coloc_all, out_pdf) {
  plot_df <- mr_all %>%
    filter(
      estimate_scale == "OR",
      method %in% c("Inverse variance weighted", "Wald ratio", "LD-adjusted IVW (r2 < 0.10)")
    ) %>%
    left_join(
      coloc_all %>% select(id.exposure = gene, outcome, PP.H4),
      by = c("id.exposure", "outcome")
    ) %>%
    mutate(
      label = sprintf("%s -> %s (PP.H4=%.2f)", id.exposure, outcome, PP.H4)
    )

  if (nrow(plot_df) == 0) return(invisible(NULL))

  p <- ggplot(plot_df, aes(x = or, y = reorder(label, or), color = method)) +
    geom_vline(xintercept = 1, linetype = "dashed", color = "grey45") +
    geom_errorbarh(aes(xmin = or_lci95, xmax = or_uci95), height = 0.2, position = position_dodge(width = 0.45)) +
    geom_point(size = 2.6, position = position_dodge(width = 0.45)) +
    scale_x_log10() +
    labs(
      title    = "Drug-Target MR: LPA and PCSK9 Inhibition on Cardiometabolic Outcomes",
      subtitle = "Odds Ratio (95% CI) per 1-SD genetically proxied target lowering",
      x        = "Odds Ratio (log scale)",
      y        = NULL,
      color    = "MR Estimator"
    ) +
    theme_minimal(base_size = 11) +
    theme(legend.position = "bottom")

  ggsave(out_pdf, plot = p, width = 9, height = 5.5)
}

# ==============================================================================
# 8. MASTER PIPELINE RUNNER
# ==============================================================================
run_arm1_pipeline <- function(cfg = CONFIG) {
  all_mr    <- list()
  all_het   <- list()
  all_plt   <- list()
  all_coloc <- list()
  all_cs    <- list()
  all_inst  <- list()

  for (t_name in names(cfg$targets)) {
    t_cfg <- cfg$targets[[t_name]]
    if (!file.exists(t_cfg$exposure_file)) {
      warning("Skipping target ", t_cfg$gene, ": exposure file not found -> ", t_cfg$exposure_file)
      next
    }
    message("\n>>> Processing target: ", t_cfg$gene, " (chr", t_cfg$chr, ":", t_cfg$start, "-", t_cfg$end, ")")

    exp_cis <- read_and_filter_cis(t_cfg$exposure_file, t_cfg$chr, t_cfg$start, t_cfg$end, cfg$col_map)
    exp_strict <- select_cis_instruments(exp_cis, t_cfg, cfg$r2_strict, cfg)
    exp_corr   <- select_cis_instruments(exp_cis, t_cfg, cfg$r2_corr, cfg)

    if (is.null(exp_strict)) next

    # Export independent cis-instruments for Arm 2 GenomeIndia lookup
    all_inst[[t_name]] <- exp_strict %>%
      transmute(
        gene          = id.exposure,
        snp           = SNP,
        chr           = chr.exposure,
        pos_grch38    = pos.exposure,
        effect_allele = effect_allele.exposure,
        other_allele  = other_allele.exposure,
        eaf_eur       = eaf.exposure,
        beta_inh      = beta.exposure,
        se_inh        = se.exposure,
        pval          = pval.exposure,
        f_stat        = f_stat.exposure
      )

    for (o_name in names(cfg$outcomes)) {
      o_cfg <- cfg$outcomes[[o_name]]
      if (!file.exists(o_cfg$file)) {
        warning("Skipping outcome ", o_name, ": outcome file not found -> ", o_cfg$file)
        next
      }
      pair_key <- paste(t_name, o_name, sep = "__")
      message("  -> Running ", t_name, " on ", o_cfg$name, " (", o_cfg$id, ")")

      out_cis <- read_and_filter_cis(o_cfg$file, t_cfg$chr, t_cfg$start, t_cfg$end, cfg$col_map)

      # 1. Primary independent MR (r2 < 0.001)
      harm_strict <- harmonise_exposure_outcome(exp_strict, out_cis, o_cfg)
      if (!is.null(harm_strict)) {
        std_res <- run_standard_mr(harm_strict, o_cfg$type)
        all_mr[[pair_key]]  <- std_res$mr
        all_het[[pair_key]] <- std_res$het
        all_plt[[pair_key]] <- std_res$pleiotropy
      }

      # 2. Secondary LD-matrix-adjusted IVW (r2 < 0.10)
      harm_corr <- harmonise_exposure_outcome(exp_corr, out_cis, o_cfg)
      if (!is.null(harm_corr)) {
        corr_res <- run_ld_adjusted_mr(harm_corr, o_cfg$type, cfg)
        all_mr[[paste0(pair_key, "_corr")]] <- corr_res
      }

      # 3. Bayesian colocalisation across full cis-window
      coloc_out <- run_cis_coloc(exp_cis, out_cis, t_cfg, o_cfg, cfg)
      all_coloc[[pair_key]] <- coloc_out$summary
      all_cs[[pair_key]]    <- coloc_out$credible_set
    }
  }

  # Combine and export all results
  mr_tbl    <- bind_rows(all_mr)
  het_tbl   <- bind_rows(all_het)
  plt_tbl   <- bind_rows(all_plt)
  coloc_tbl <- bind_rows(all_coloc)
  cs_tbl    <- bind_rows(all_cs)
  inst_tbl  <- bind_rows(all_inst)

  fwrite(mr_tbl,    file.path(cfg$out_dir, "arm1_mr_results.csv"))
  fwrite(het_tbl,   file.path(cfg$out_dir, "arm1_heterogeneity.csv"))
  fwrite(plt_tbl,   file.path(cfg$out_dir, "arm1_pleiotropy.csv"))
  fwrite(coloc_tbl, file.path(cfg$out_dir, "arm1_coloc_summary.csv"))
  fwrite(cs_tbl,    file.path(cfg$out_dir, "arm1_coloc_credible_sets_for_genomeindia.tsv"), sep = "\t")
  fwrite(inst_tbl,  file.path(cfg$out_dir, "arm1_instruments_for_genomeindia.tsv"), sep = "\t")

  plot_mr_forest(mr_tbl, coloc_tbl, file.path(cfg$out_dir, "arm1_forest_plot.pdf"))

  message("\nArm 1 pipeline complete. Outputs written to: ", cfg$out_dir)
  invisible(list(mr = mr_tbl, coloc = coloc_tbl, instruments = inst_tbl, credible_sets = cs_tbl))
}

# Execute pipeline when run directly via Rscript
if (sys.nframe() == 0) {
  run_arm1_pipeline(CONFIG)
}
