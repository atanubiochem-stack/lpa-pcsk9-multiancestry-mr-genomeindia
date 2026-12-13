#!/usr/bin/env Rscript
# ==============================================================================
# Arm 1B: South Asian (SAS) Cross-Ancestry Replication MR & Colocalisation
# Targets:   LPA (Pan-UKBB CSA 30790) and PCSK9 (UKB-PPP CSA syn51516472)
# Outcomes:  Pan-UKBB CSA CAD (phecode 411.4), AIS (icd10 I63),
#            T2D (phecode 250.2), and LDL-C positive control (30780)
# LD Ref:    1000 Genomes Phase 3 SAS (data/ld_ref/SAS)
# Concordance: Compares Arm 1A (EUR) vs Arm 1B (SAS) via directional agreement
#              and Cochran's Q heterogeneity test (p_het).
# ==============================================================================

source("arm1_lpa_pcsk9_drug_target_mr.R")

CONFIG_ARM1B <- list(
  out_dir   = "results/arm1b_sas",
  plink_bin = genetics.binaRies::get_plink_binary(),
  ld_bfile  = "data/ld_ref/SAS",

  targets = list(
    LPA = list(
      gene          = "LPA",
      chr           = 6L,
      start         = 160531482L - 200000L,
      end           = 160664275L + 200000L,
      exposure_name = "Plasma Lipoprotein(a) lowering",
      exposure_file = "data/pan_ukbb/PanUKBB_CSA_30790_Lpa_GRCh38.tsv.gz",
      exposure_n    = 7400L,
      sd_unit       = 1.0
    ),
    PCSK9 = list(
      gene          = "PCSK9",
      chr           = 1L,
      start         = 55039447L - 200000L,
      end           = 55064852L + 200000L,
      exposure_name = "Plasma PCSK9 lowering",
      exposure_file = "data/pan_ukbb/syn51516472_UKBPPP_CSA_PCSK9_GRCh38.tsv.gz",
      exposure_n    = 899L,
      sd_unit       = 1.0
    )
  ),

  outcomes = list(
    CAD = list(
      id       = "PanUKBB_CSA_411.4",
      name     = "Coronary Artery Disease",
      file     = "data/pan_ukbb/PanUKBB_CSA_411.4_CAD_GRCh38.tsv.gz",
      type     = "cc",
      ncase    = 1028L,
      ncontrol = 7496L
    ),
    AIS = list(
      id       = "PanUKBB_CSA_I63",
      name     = "Ischaemic Stroke",
      file     = "data/pan_ukbb/PanUKBB_CSA_I63_AIS_GRCh38.tsv.gz",
      type     = "cc",
      ncase    = 80L,
      ncontrol = 8796L
    ),
    T2D = list(
      id       = "PanUKBB_CSA_250.2",
      name     = "Type 2 Diabetes (Safety)",
      file     = "data/pan_ukbb/PanUKBB_CSA_250.2_T2D_GRCh38.tsv.gz",
      type     = "cc",
      ncase    = 1664L,
      ncontrol = 7181L
    ),
    LDLC_PosCtrl = list(
      id      = "PanUKBB_CSA_30780",
      name    = "LDL Cholesterol (Positive Control)",
      file    = "data/pan_ukbb/PanUKBB_CSA_30780_LDLC_GRCh38.tsv.gz",
      type    = "quant",
      nsample = 8404L
    )
  ),

  col_map = CONFIG$col_map,

  p_thresh    = 5e-8,
  f_stat_min  = 10.0,
  maf_min     = 0.005,
  r2_strict   = 0.001,
  r2_corr     = 0.10,
  kb_window   = 10000L,
  coloc_p1    = 1e-4,
  coloc_p2    = 1e-4,
  coloc_p12   = 1e-5,
  pph4_thresh = 0.80
)

compute_cross_ancestry_concordance <- function(arm1a_csv, arm1b_df, out_csv) {
  if (!file.exists(arm1a_csv) || nrow(arm1b_df) == 0) return(invisible(NULL))
  eur <- fread(arm1a_csv, data.table = FALSE)

  map_tier <- function(m) {
    dplyr::case_when(
      m %in% c("Inverse variance weighted", "Wald ratio") ~ "Primary MR (IVW / Wald)",
      m == "LD-adjusted IVW (r2 < 0.10)" ~ "LD-adjusted IVW (r2 < 0.10)",
      TRUE ~ NA_character_
    )
  }

  eur_sub <- eur %>%
    mutate(tier = map_tier(method)) %>%
    filter(!is.na(tier)) %>%
    select(
      id.exposure, outcome, tier,
      method_eur = method, nsnp_eur = nsnp,
      b_eur = b, se_eur = se, pval_eur = pval,
      or_eur = or, or_lci95_eur = or_lci95, or_uci95_eur = or_uci95
    )

  sas_sub <- arm1b_df %>%
    mutate(tier = map_tier(method)) %>%
    filter(!is.na(tier)) %>%
    select(
      id.exposure, outcome, tier,
      method_sas = method, nsnp_sas = nsnp,
      b_sas = b, se_sas = se, pval_sas = pval,
      or_sas = or, or_lci95_sas = or_lci95, or_uci95_sas = or_uci95
    )

  conc <- inner_join(eur_sub, sas_sub, by = c("id.exposure", "outcome", "tier")) %>%
    mutate(
      same_direction = sign(b_eur) == sign(b_sas),
      cochran_q      = ((b_eur - b_sas)^2) / (se_eur^2 + se_sas^2),
      p_het          = pchisq(cochran_q, df = 1, lower.tail = FALSE),
      consistent_het = p_het > 0.05
    )

  fwrite(conc, out_csv)
  message("Cross-ancestry concordance written to: ", out_csv)
  conc
}

if (sys.nframe() == 0) {
  dir.create(CONFIG_ARM1B$out_dir, recursive = TRUE, showWarnings = FALSE)
  res_1b <- run_arm1_pipeline(CONFIG_ARM1B)
  compute_cross_ancestry_concordance(
    arm1a_csv = file.path(CONFIG$out_dir, "arm1_mr_results.csv"),
    arm1b_df  = res_1b$mr,
    out_csv   = file.path(CONFIG_ARM1B$out_dir, "arm1b_eur_vs_sas_concordance.csv")
  )
}
