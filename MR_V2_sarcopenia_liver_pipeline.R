
############################################################
# MR V2 pipeline: sarcopenia-related traits and liver phenotypes
#
# Purpose
# -------
# Re-organized MR analysis after methodological adjustment:
#   1) Treat "sarcopenia" as sarcopenia-related traits:
#        - muscle strength
#        - muscle mass
#        - physical performance
#   2) Treat liver outcomes by biological stage:
#        - primary: liver enzymes and steatosis
#        - secondary: fibrosis/cirrhosis
#        - exploratory: HCC / liver cancer
#   3) Add stricter data cleaning:
#        - genome-wide IVs
#        - LD clumping
#        - harmonization
#        - palindromic / ambiguous SNP handling
#        - EAF-difference filtering
#        - F-statistics
#        - Steiger filtering
#        - heterogeneity, Egger intercept, MR-PRESSO, leave-one-out
#   4) Add optional MVMR:
#        - muscle trait + BMI
#        - muscle trait + BMI + T2D
#        - muscle trait + BMI + lipids
#
# Input
# -----
# A trait configuration CSV:
#   MR_V2_trait_config.csv
#
# The first time this script runs, it will create a template and stop.
# Fill in IEU OpenGWAS IDs in that CSV, then re-run this script.
#
# Output
# ------
# D:/r/MR_V2_sarcopenia_liver_process/results
#
# Required packages
# -----------------
# TwoSampleMR, ieugwasr, dplyr, readr, tidyr, purrr, stringr, ggplot2
# Optional:
# MRPRESSO
#
############################################################


############################################################
# 0. User settings
############################################################

rm(list = ls())

PROJECT_DIR <- "D:/r/MR_V2_sarcopenia_liver_process"

CONFIG_FILE <- file.path(PROJECT_DIR, "MR_V2_trait_config.csv")
RESULT_DIR  <- file.path(PROJECT_DIR, "results")
CACHE_DIR   <- file.path(PROJECT_DIR, "cache")
HARM_DIR    <- file.path(RESULT_DIR, "harmonised_pairs")
LOO_DIR     <- file.path(RESULT_DIR, "leave_one_out")

dir.create(PROJECT_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(RESULT_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(CACHE_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(HARM_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(LOO_DIR, showWarnings = FALSE, recursive = TRUE)

# Main IV settings.
P_IV_MAIN <- 5e-8
CLUMP_R2 <- 0.001
CLUMP_KB <- 10000

# Optional relaxed IV analysis. Use only as exploratory sensitivity analysis.
RUN_RELAXED_IV_ANALYSIS <- FALSE
P_IV_RELAXED <- 1e-6

# Harmonization setting:
# action = 2 attempts to infer positive-strand alleles using allele frequencies.
# action = 3 removes all palindromic SNPs.
HARMONISE_ACTION <- 2

# EAF filtering:
# If both eaf.exposure and eaf.outcome exist, SNPs with large EAF mismatch are removed.
EAF_DIFF_MAX <- 0.20

# Minimal number of SNPs for MR.
MIN_SNPS_FOR_MR <- 3
MIN_SNPS_FOR_EGGER <- 3
MIN_SNPS_FOR_PRESSO <- 4

# MR-PRESSO can be slow.
RUN_MRPRESSO <- TRUE
MRPRESSO_NB_DISTRIBUTION <- 1000

# Leave-one-out can create many rows.
RUN_LEAVE_ONE_OUT <- TRUE

# MVMR is optional and requires covariate GWAS IDs in the config.
RUN_MVMR <- TRUE

# Set this if you use authenticated OpenGWAS access.
# ieugwasr::set_opengwas_jwt("YOUR_TOKEN")
# Or store OPENGWAS_JWT in .Renviron.


############################################################
# 1. Packages
############################################################

required_pkgs <- c(
  "TwoSampleMR", "ieugwasr",
  "dplyr", "readr", "tidyr", "purrr", "stringr",
  "tibble", "ggplot2"
)

for (p in required_pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) {
    stop(
      "Package not installed: ", p, "\n",
      "Please install it before running this script."
    )
  }
}

library(TwoSampleMR)
library(ieugwasr)
library(dplyr)
library(readr)
library(tidyr)
library(purrr)
library(stringr)
library(tibble)
library(ggplot2)

has_mrpresso <- requireNamespace("MRPRESSO", quietly = TRUE)


############################################################
# 2. Create config template if absent
############################################################

create_config_template <- function(path) {

  template <- tribble(
    ~role, ~trait_group, ~trait_name, ~id, ~priority, ~outcome_type, ~sample_overlap_flag, ~notes,

    # Exposures: fill OpenGWAS IDs.
    "exposure", "muscle_strength", "Grip strength", "", "primary", "", "possible_UKB", "Use strongest available handgrip GWAS. Do not call this clinical sarcopenia.",
    "exposure", "muscle_strength", "Low hand grip strength", "", "primary", "", "possible_UKB", "Binary or low-grip GWAS if available.",
    "exposure", "muscle_mass", "Appendicular lean mass", "", "primary", "", "possible_UKB", "Prefer appendicular lean mass or limb lean mass.",
    "exposure", "muscle_mass", "Fat-free mass", "", "secondary", "", "possible_UKB", "Sensitivity exposure.",
    "exposure", "physical_performance", "Walking pace", "", "secondary", "", "possible_UKB", "Physical performance proxy.",

    # Primary outcomes.
    "outcome", "liver_enzyme_primary", "Alanine aminotransferase", "", "primary", "continuous", "possible_UKB", "Example previously used by user may be ukb-d-30620_irnt; verify in OpenGWAS.",
    "outcome", "liver_enzyme_primary", "Aspartate aminotransferase", "", "primary", "continuous", "possible_UKB", "Example previously used by user may be ukb-d-30650_irnt; verify in OpenGWAS.",
    "outcome", "liver_enzyme_primary", "Gamma-glutamyl transferase", "", "primary", "continuous", "possible_UKB", "Example previously used by user may be ukb-d-30730_irnt; verify in OpenGWAS.",
    "outcome", "liver_enzyme_primary", "Alkaline phosphatase", "", "primary", "continuous", "possible_UKB", "Verify exact OpenGWAS ID before use.",
    "outcome", "steatosis_primary", "NAFLD / MASLD", "", "primary", "binary", "prefer_non_UKB", "Use FinnGen or other non-overlapping source if available.",

    # Secondary outcomes.
    "outcome", "fibrosis_cirrhosis_secondary", "Liver fibrosis", "", "secondary", "binary", "prefer_non_UKB", "Use if available; otherwise omit.",
    "outcome", "fibrosis_cirrhosis_secondary", "Liver cirrhosis", "", "secondary", "binary", "prefer_non_UKB", "Use if available; otherwise omit.",

    # Exploratory cancer outcomes.
    "outcome", "cancer_exploratory", "Hepatocellular carcinoma", "", "exploratory", "binary", "prefer_non_UKB", "Exploratory only. Avoid broad liver/bile duct cancer as pure HCC.",
    "outcome", "cancer_exploratory", "Liver and intrahepatic bile duct cancer", "", "exploratory", "binary", "prefer_non_UKB", "Broad endpoint; do not call pure HCC.",

    # MVMR covariates.
    "mvmr_covariate", "adiposity", "BMI", "", "covariate", "", "possible_UKB", "Main MVMR covariate.",
    "mvmr_covariate", "diabetes", "Type 2 diabetes", "", "covariate", "", "prefer_non_UKB", "Optional MVMR covariate.",
    "mvmr_covariate", "lipids", "Triglycerides", "", "covariate", "", "possible_UKB", "Optional MVMR covariate.",
    "mvmr_covariate", "lipids", "HDL cholesterol", "", "covariate", "", "possible_UKB", "Optional MVMR covariate.",
    "mvmr_covariate", "lipids", "LDL cholesterol", "", "covariate", "", "possible_UKB", "Optional MVMR covariate."
  )

  write_csv(template, path)
}

if (!file.exists(CONFIG_FILE)) {
  create_config_template(CONFIG_FILE)
  stop(
    "A config template has been created:\n",
    CONFIG_FILE, "\n\n",
    "Please fill in IEU OpenGWAS IDs in the 'id' column, save the file, and re-run this script.\n",
    "Keep 'outcome_type' as continuous or binary for outcomes."
  )
}


############################################################
# 3. Load and validate configuration
############################################################

cfg <- read_csv(CONFIG_FILE, show_col_types = FALSE) %>%
  mutate(
    id = str_trim(as.character(id)),
    role = str_trim(as.character(role)),
    trait_group = str_trim(as.character(trait_group)),
    trait_name = str_trim(as.character(trait_name)),
    priority = str_trim(as.character(priority)),
    outcome_type = str_trim(as.character(outcome_type)),
    sample_overlap_flag = str_trim(as.character(sample_overlap_flag))
  ) %>%
  filter(!is.na(id), id != "")

if (nrow(cfg) == 0) {
  stop("No GWAS IDs found in config. Please fill in MR_V2_trait_config.csv.")
}

exposure_cfg <- cfg %>% filter(role == "exposure")
outcome_cfg  <- cfg %>% filter(role == "outcome")
covar_cfg    <- cfg %>% filter(role == "mvmr_covariate")

if (nrow(exposure_cfg) == 0) stop("No exposure IDs provided.")
if (nrow(outcome_cfg) == 0) stop("No outcome IDs provided.")

# Ensure outcome_type is available.
outcome_cfg <- outcome_cfg %>%
  mutate(
    outcome_type = ifelse(outcome_type %in% c("binary", "continuous"), outcome_type, "continuous")
  )

write_csv(cfg, file.path(RESULT_DIR, "00_analysis_trait_config_used.csv"))


############################################################
# 4. OpenGWAS ID validation
############################################################

safe_gwasinfo <- function(id) {
  tryCatch({
    x <- ieugwasr::gwasinfo(id)
    if (is.null(x) || nrow(x) == 0) {
      return(tibble(id_checked = id, available = FALSE, error = "No metadata returned"))
    }
    as_tibble(x) %>%
      mutate(id_checked = id, available = TRUE, error = NA_character_)
  }, error = function(e) {
    tibble(id_checked = id, available = FALSE, error = e$message)
  })
}

id_check <- map_dfr(unique(cfg$id), safe_gwasinfo)

write_csv(id_check, file.path(RESULT_DIR, "01_OpenGWAS_ID_check.csv"))

unavailable <- id_check %>%
  filter(available == FALSE) %>%
  pull(id_checked) %>%
  unique()

if (length(unavailable) > 0) {
  warning(
    "Some IDs failed metadata check and will be skipped:\n",
    paste(unavailable, collapse = ", ")
  )
  cfg <- cfg %>% filter(!id %in% unavailable)
  exposure_cfg <- cfg %>% filter(role == "exposure")
  outcome_cfg  <- cfg %>% filter(role == "outcome")
  covar_cfg    <- cfg %>% filter(role == "mvmr_covariate")
}


############################################################
# 5. Helper functions
############################################################

safe_file_name <- function(x) {
  x %>%
    str_replace_all("[^A-Za-z0-9_\\-]+", "_") %>%
    str_sub(1, 120)
}

extract_or_cache_instruments <- function(exposure_id, p1 = P_IV_MAIN, analysis_label = "main") {

  cache_file <- file.path(
    CACHE_DIR,
    paste0("instruments_", safe_file_name(exposure_id), "_p", format(p1, scientific = TRUE), "_", analysis_label, ".rds")
  )

  if (file.exists(cache_file)) {
    return(readRDS(cache_file))
  }

  message("Extracting instruments for ", exposure_id, " at p < ", p1)

  dat <- tryCatch({
    TwoSampleMR::extract_instruments(
      outcomes = exposure_id,
      p1 = p1,
      clump = TRUE,
      r2 = CLUMP_R2,
      kb = CLUMP_KB
    )
  }, error = function(e) {
    message("Instrument extraction failed for ", exposure_id, ": ", e$message)
    return(NULL)
  })

  if (!is.null(dat)) {
    saveRDS(dat, cache_file)
  }

  dat
}

extract_outcome_or_cache <- function(snps, outcome_id) {

  snp_key <- digest_snp_vector(snps)
  cache_file <- file.path(
    CACHE_DIR,
    paste0("outcome_", safe_file_name(outcome_id), "_", snp_key, ".rds")
  )

  if (file.exists(cache_file)) {
    return(readRDS(cache_file))
  }

  message("Extracting outcome data for ", outcome_id, " with ", length(snps), " SNPs")

  out <- tryCatch({
    TwoSampleMR::extract_outcome_data(
      snps = snps,
      outcomes = outcome_id,
      proxies = FALSE
    )
  }, error = function(e) {
    message("Outcome extraction failed for ", outcome_id, ": ", e$message)
    return(NULL)
  })

  if (!is.null(out)) {
    saveRDS(out, cache_file)
  }

  out
}

# Avoid dependency on digest package.
digest_snp_vector <- function(snps) {
  x <- paste(sort(unique(snps)), collapse = "_")
  paste0("n", length(unique(snps)), "_", abs(sum(utf8ToInt(x))) %% 100000000)
}

harmonise_and_qc <- function(exp_dat, out_dat, exposure_row, outcome_row) {

  if (is.null(exp_dat) || is.null(out_dat)) return(NULL)
  if (nrow(exp_dat) == 0 || nrow(out_dat) == 0) return(NULL)

  hdat <- tryCatch({
    TwoSampleMR::harmonise_data(
      exposure_dat = exp_dat,
      outcome_dat = out_dat,
      action = HARMONISE_ACTION
    )
  }, error = function(e) {
    message("Harmonisation failed: ", e$message)
    return(NULL)
  })

  if (is.null(hdat) || nrow(hdat) == 0) return(NULL)

  hdat <- hdat %>%
    mutate(
      exposure_trait_group = exposure_row$trait_group,
      exposure_trait_name_config = exposure_row$trait_name,
      outcome_trait_group = outcome_row$trait_group,
      outcome_trait_name_config = outcome_row$trait_name,
      outcome_priority = outcome_row$priority,
      outcome_type_config = outcome_row$outcome_type,
      sample_overlap_flag = paste(exposure_row$sample_overlap_flag, outcome_row$sample_overlap_flag, sep = " | "),
      F_stat = (beta.exposure / se.exposure)^2
    )

  # Keep harmonised SNPs marked for MR.
  if ("mr_keep" %in% names(hdat)) {
    hdat <- hdat %>% filter(mr_keep == TRUE)
  }

  # EAF-difference filtering.
  if (all(c("eaf.exposure", "eaf.outcome") %in% names(hdat))) {
    hdat <- hdat %>%
      mutate(
        eaf_diff = abs(eaf.exposure - eaf.outcome),
        eaf_diff_keep = is.na(eaf_diff) | eaf_diff <= EAF_DIFF_MAX
      ) %>%
      filter(eaf_diff_keep == TRUE)
  } else {
    hdat$eaf_diff <- NA_real_
    hdat$eaf_diff_keep <- NA
  }

  hdat
}

safe_steiger_filtering <- function(hdat) {

  out <- tryCatch({
    TwoSampleMR::steiger_filtering(hdat)
  }, error = function(e) {
    message("Steiger filtering failed: ", e$message)
    hdat$steiger_dir <- NA
    hdat$steiger_pval <- NA_real_
    hdat$steiger_error <- e$message
    hdat
  })

  out
}

run_mr_methods <- function(hdat, analysis_set) {

  if (is.null(hdat) || nrow(hdat) < MIN_SNPS_FOR_MR) return(tibble())

  methods <- c(
    "mr_ivw_mre",
    "mr_weighted_median",
    "mr_egger_regression",
    "mr_weighted_mode"
  )

  # MR-Egger is not meaningful with very few SNPs. TwoSampleMR will usually handle this,
  # but we keep the method list simple and catch errors.
  res <- tryCatch({
    TwoSampleMR::mr(hdat, method_list = methods)
  }, error = function(e) {
    message("MR failed: ", e$message)
    return(tibble())
  })

  if (nrow(res) == 0) return(tibble())

  res %>%
    as_tibble() %>%
    mutate(
      analysis_set = analysis_set,
      nsnp_qc = length(unique(hdat$SNP)),
      mean_F = mean(hdat$F_stat, na.rm = TRUE),
      min_F = min(hdat$F_stat, na.rm = TRUE),
      weak_iv_flag = min_F < 10
    )
}

run_heterogeneity <- function(hdat, analysis_set) {

  if (is.null(hdat) || nrow(hdat) < MIN_SNPS_FOR_MR) return(tibble())

  tryCatch({
    TwoSampleMR::mr_heterogeneity(hdat) %>%
      as_tibble() %>%
      mutate(analysis_set = analysis_set)
  }, error = function(e) {
    tibble(analysis_set = analysis_set, heterogeneity_error = e$message)
  })
}

run_pleiotropy <- function(hdat, analysis_set) {

  if (is.null(hdat) || nrow(hdat) < MIN_SNPS_FOR_EGGER) return(tibble())

  tryCatch({
    TwoSampleMR::mr_pleiotropy_test(hdat) %>%
      as_tibble() %>%
      mutate(analysis_set = analysis_set)
  }, error = function(e) {
    tibble(analysis_set = analysis_set, pleiotropy_error = e$message)
  })
}

run_leave_one_out <- function(hdat, analysis_set, pair_tag) {

  if (!RUN_LEAVE_ONE_OUT) return(tibble())
  if (is.null(hdat) || nrow(hdat) < 4) return(tibble())

  out <- tryCatch({
    TwoSampleMR::mr_leaveoneout(hdat) %>%
      as_tibble() %>%
      mutate(analysis_set = analysis_set)
  }, error = function(e) {
    tibble(analysis_set = analysis_set, leave_one_out_error = e$message)
  })

  write_csv(out, file.path(LOO_DIR, paste0("leave_one_out_", safe_file_name(pair_tag), "_", analysis_set, ".csv")))
  out
}

run_mrpresso <- function(hdat, analysis_set) {

  if (!RUN_MRPRESSO || !has_mrpresso) return(tibble())
  if (is.null(hdat) || nrow(hdat) < MIN_SNPS_FOR_PRESSO) return(tibble())

  presso_dat <- hdat %>%
    select(SNP, beta.exposure, beta.outcome, se.exposure, se.outcome) %>%
    filter(
      !is.na(beta.exposure), !is.na(beta.outcome),
      !is.na(se.exposure), !is.na(se.outcome)
    )

  if (nrow(presso_dat) < MIN_SNPS_FOR_PRESSO) return(tibble())

  out <- tryCatch({
    pr <- MRPRESSO::mr_presso(
      BetaOutcome = "beta.outcome",
      BetaExposure = "beta.exposure",
      SdOutcome = "se.outcome",
      SdExposure = "se.exposure",
      OUTLIERtest = TRUE,
      DISTORTIONtest = TRUE,
      data = presso_dat,
      NbDistribution = MRPRESSO_NB_DISTRIBUTION,
      SignifThreshold = 0.05
    )

    global_p <- NA_real_
    n_outliers <- NA_integer_

    if (!is.null(pr$`MR-PRESSO results`$`Global Test`$Pvalue)) {
      global_p <- suppressWarnings(as.numeric(pr$`MR-PRESSO results`$`Global Test`$Pvalue))
    }

    if (!is.null(pr$`MR-PRESSO results`$`Outlier Test`)) {
      n_outliers <- nrow(pr$`MR-PRESSO results`$`Outlier Test`)
    }

    tibble(
      analysis_set = analysis_set,
      presso_global_p = global_p,
      presso_n_outliers = n_outliers,
      presso_status = "success"
    )
  }, error = function(e) {
    tibble(
      analysis_set = analysis_set,
      presso_global_p = NA_real_,
      presso_n_outliers = NA_integer_,
      presso_status = paste0("failed: ", e$message)
    )
  })

  out
}

add_pair_metadata <- function(df, exposure_row, outcome_row, p_threshold, iv_label) {

  if (is.null(df) || nrow(df) == 0) return(tibble())

  df %>%
    mutate(
      exposure_id_config = exposure_row$id,
      exposure_name_config = exposure_row$trait_name,
      exposure_group_config = exposure_row$trait_group,
      outcome_id_config = outcome_row$id,
      outcome_name_config = outcome_row$trait_name,
      outcome_group_config = outcome_row$trait_group,
      outcome_priority = outcome_row$priority,
      outcome_type_config = outcome_row$outcome_type,
      p_threshold = p_threshold,
      iv_label = iv_label,
      sample_overlap_flag = paste(exposure_row$sample_overlap_flag, outcome_row$sample_overlap_flag, sep = " | ")
    )
}


############################################################
# 6. Run univariable MR
############################################################

run_uvmr_pair <- function(exposure_row, outcome_row, p_threshold = P_IV_MAIN, iv_label = "main_GWS") {

  exposure_id <- exposure_row$id
  outcome_id <- outcome_row$id

  pair_tag <- paste(exposure_row$trait_name, outcome_row$trait_name, exposure_id, outcome_id, sep = "__")
  message("\n===== UVMR pair: ", exposure_row$trait_name, " -> ", outcome_row$trait_name, " =====")

  exp_dat <- extract_or_cache_instruments(exposure_id, p1 = p_threshold, analysis_label = iv_label)

  if (is.null(exp_dat) || nrow(exp_dat) == 0) {
    return(list(
      instrument_qc = tibble(
        exposure_id_config = exposure_id,
        outcome_id_config = outcome_id,
        exposure_name_config = exposure_row$trait_name,
        outcome_name_config = outcome_row$trait_name,
        p_threshold = p_threshold,
        iv_label = iv_label,
        n_instruments_raw = 0,
        n_harmonised = 0,
        n_steiger = 0,
        mean_F = NA_real_,
        min_F = NA_real_,
        status = "no instruments"
      ),
      mr = tibble(), heterogeneity = tibble(), pleiotropy = tibble(),
      presso = tibble(), steiger = tibble()
    ))
  }

  out_dat <- extract_outcome_or_cache(exp_dat$SNP, outcome_id)
  hdat <- harmonise_and_qc(exp_dat, out_dat, exposure_row, outcome_row)

  if (is.null(hdat) || nrow(hdat) == 0) {
    return(list(
      instrument_qc = tibble(
        exposure_id_config = exposure_id,
        outcome_id_config = outcome_id,
        exposure_name_config = exposure_row$trait_name,
        outcome_name_config = outcome_row$trait_name,
        p_threshold = p_threshold,
        iv_label = iv_label,
        n_instruments_raw = nrow(exp_dat),
        n_harmonised = 0,
        n_steiger = 0,
        mean_F = NA_real_,
        min_F = NA_real_,
        status = "no harmonised SNPs after QC"
      ),
      mr = tibble(), heterogeneity = tibble(), pleiotropy = tibble(),
      presso = tibble(), steiger = tibble()
    ))
  }

  hdat <- safe_steiger_filtering(hdat)

  # Save harmonised pair.
  write_csv(
    hdat,
    file.path(HARM_DIR, paste0("harmonised_", safe_file_name(pair_tag), "_", iv_label, ".csv"))
  )

  hdat_steiger <- hdat

  if ("steiger_dir" %in% names(hdat_steiger)) {
    # Keep SNPs with correct direction. If Steiger failed and steiger_dir is NA,
    # we keep the SNPs but mark this later.
    if (any(!is.na(hdat_steiger$steiger_dir))) {
      hdat_steiger <- hdat_steiger %>%
        filter(is.na(steiger_dir) | steiger_dir == TRUE)
    }
  }

  # Instrument QC summary.
  instrument_qc <- tibble(
    exposure_id_config = exposure_id,
    outcome_id_config = outcome_id,
    exposure_name_config = exposure_row$trait_name,
    outcome_name_config = outcome_row$trait_name,
    exposure_group_config = exposure_row$trait_group,
    outcome_group_config = outcome_row$trait_group,
    outcome_priority = outcome_row$priority,
    p_threshold = p_threshold,
    iv_label = iv_label,
    n_instruments_raw = nrow(exp_dat),
    n_harmonised = nrow(hdat),
    n_steiger = nrow(hdat_steiger),
    mean_F = mean(hdat$F_stat, na.rm = TRUE),
    min_F = min(hdat$F_stat, na.rm = TRUE),
    n_F_lt_10 = sum(hdat$F_stat < 10, na.rm = TRUE),
    n_large_eaf_diff_removed = ifelse("eaf_diff_keep" %in% names(hdat), sum(hdat$eaf_diff_keep == FALSE, na.rm = TRUE), NA_integer_),
    n_steiger_wrong_direction = ifelse("steiger_dir" %in% names(hdat), sum(hdat$steiger_dir == FALSE, na.rm = TRUE), NA_integer_),
    status = "success"
  )

  steiger_summary <- hdat %>%
    summarise(
      n_total = n(),
      n_steiger_true = ifelse("steiger_dir" %in% names(.), sum(steiger_dir == TRUE, na.rm = TRUE), NA_integer_),
      n_steiger_false = ifelse("steiger_dir" %in% names(.), sum(steiger_dir == FALSE, na.rm = TRUE), NA_integer_),
      n_steiger_na = ifelse("steiger_dir" %in% names(.), sum(is.na(steiger_dir)), NA_integer_),
      median_steiger_pval = ifelse("steiger_pval" %in% names(.), median(steiger_pval, na.rm = TRUE), NA_real_)
    ) %>%
    mutate(
      exposure_id_config = exposure_id,
      outcome_id_config = outcome_id,
      exposure_name_config = exposure_row$trait_name,
      outcome_name_config = outcome_row$trait_name,
      p_threshold = p_threshold,
      iv_label = iv_label
    )

  # Run MR on both datasets.
  mr_raw <- run_mr_methods(hdat, "harmonised_QC") %>%
    add_pair_metadata(exposure_row, outcome_row, p_threshold, iv_label)

  mr_steiger <- run_mr_methods(hdat_steiger, "steiger_filtered") %>%
    add_pair_metadata(exposure_row, outcome_row, p_threshold, iv_label)

  hetero_raw <- run_heterogeneity(hdat, "harmonised_QC") %>%
    add_pair_metadata(exposure_row, outcome_row, p_threshold, iv_label)

  hetero_steiger <- run_heterogeneity(hdat_steiger, "steiger_filtered") %>%
    add_pair_metadata(exposure_row, outcome_row, p_threshold, iv_label)

  pleio_raw <- run_pleiotropy(hdat, "harmonised_QC") %>%
    add_pair_metadata(exposure_row, outcome_row, p_threshold, iv_label)

  pleio_steiger <- run_pleiotropy(hdat_steiger, "steiger_filtered") %>%
    add_pair_metadata(exposure_row, outcome_row, p_threshold, iv_label)

  presso_raw <- run_mrpresso(hdat, "harmonised_QC") %>%
    add_pair_metadata(exposure_row, outcome_row, p_threshold, iv_label)

  presso_steiger <- run_mrpresso(hdat_steiger, "steiger_filtered") %>%
    add_pair_metadata(exposure_row, outcome_row, p_threshold, iv_label)

  if (RUN_LEAVE_ONE_OUT) {
    invisible(run_leave_one_out(hdat, "harmonised_QC", pair_tag))
    invisible(run_leave_one_out(hdat_steiger, "steiger_filtered", pair_tag))
  }

  list(
    instrument_qc = instrument_qc,
    mr = bind_rows(mr_raw, mr_steiger),
    heterogeneity = bind_rows(hetero_raw, hetero_steiger),
    pleiotropy = bind_rows(pleio_raw, pleio_steiger),
    presso = bind_rows(presso_raw, presso_steiger),
    steiger = steiger_summary
  )
}

pairs <- crossing(
  exposure_index = seq_len(nrow(exposure_cfg)),
  outcome_index = seq_len(nrow(outcome_cfg))
)

uvmr_results_main <- pmap(
  pairs,
  function(exposure_index, outcome_index) {
    run_uvmr_pair(
      exposure_cfg[exposure_index, ],
      outcome_cfg[outcome_index, ],
      p_threshold = P_IV_MAIN,
      iv_label = "main_GWS"
    )
  }
)

if (RUN_RELAXED_IV_ANALYSIS) {
  uvmr_results_relaxed <- pmap(
    pairs,
    function(exposure_index, outcome_index) {
      run_uvmr_pair(
        exposure_cfg[exposure_index, ],
        outcome_cfg[outcome_index, ],
        p_threshold = P_IV_RELAXED,
        iv_label = "relaxed_exploratory"
      )
    }
  )
  uvmr_results_all <- c(uvmr_results_main, uvmr_results_relaxed)
} else {
  uvmr_results_all <- uvmr_results_main
}

instrument_qc_all <- map_dfr(uvmr_results_all, "instrument_qc")
mr_all <- map_dfr(uvmr_results_all, "mr")
heterogeneity_all <- map_dfr(uvmr_results_all, "heterogeneity")
pleiotropy_all <- map_dfr(uvmr_results_all, "pleiotropy")
presso_all <- map_dfr(uvmr_results_all, "presso")
steiger_all <- map_dfr(uvmr_results_all, "steiger")

write_csv(instrument_qc_all, file.path(RESULT_DIR, "02_instrument_QC_summary.csv"))
write_csv(mr_all, file.path(RESULT_DIR, "03_UVMR_all_methods.csv"))
write_csv(heterogeneity_all, file.path(RESULT_DIR, "04_UVMR_heterogeneity.csv"))
write_csv(pleiotropy_all, file.path(RESULT_DIR, "05_UVMR_Egger_intercept_pleiotropy.csv"))
write_csv(presso_all, file.path(RESULT_DIR, "06_UVMR_MRPRESSO.csv"))
write_csv(steiger_all, file.path(RESULT_DIR, "07_UVMR_Steiger_summary.csv"))


############################################################
# 7. Build MR evidence table with FDR and flags
############################################################

ivw_pattern <- "Inverse variance weighted"

mr_evidence <- mr_all %>%
  filter(
    str_detect(method, ivw_pattern),
    iv_label == "main_GWS",
    analysis_set == "steiger_filtered"
  ) %>%
  mutate(
    outcome_family_for_fdr = case_when(
      outcome_priority == "primary" ~ paste0("primary_", outcome_group_config),
      outcome_priority == "secondary" ~ paste0("secondary_", outcome_group_config),
      outcome_priority == "exploratory" ~ paste0("exploratory_", outcome_group_config),
      TRUE ~ outcome_group_config
    ),
    OR = ifelse(outcome_type_config == "binary", exp(b), NA_real_),
    OR_lci95 = ifelse(outcome_type_config == "binary", exp(b - 1.96 * se), NA_real_),
    OR_uci95 = ifelse(outcome_type_config == "binary", exp(b + 1.96 * se), NA_real_),
    beta_lci95 = b - 1.96 * se,
    beta_uci95 = b + 1.96 * se
  ) %>%
  group_by(outcome_family_for_fdr) %>%
  mutate(FDR_family = p.adjust(pval, method = "fdr")) %>%
  ungroup() %>%
  group_by(outcome_priority) %>%
  mutate(FDR_by_priority = p.adjust(pval, method = "fdr")) %>%
  ungroup() %>%
  mutate(
    pass_nominal = pval < 0.05,
    pass_family_FDR = FDR_family < 0.05,
    weak_iv_warning = weak_iv_flag,
    hcc_or_cancer_exploratory_warning = outcome_priority == "exploratory",
    likely_sample_overlap_warning = str_detect(sample_overlap_flag, "UKB")
  )

write_csv(mr_evidence, file.path(RESULT_DIR, "08_UVMR_IVW_main_Steiger_filtered_FDR_evidence_table.csv"))

# Also save a manuscript-friendly version.
mr_manuscript <- mr_evidence %>%
  transmute(
    exposure = exposure_name_config,
    exposure_group = exposure_group_config,
    outcome = outcome_name_config,
    outcome_group = outcome_group_config,
    priority = outcome_priority,
    nsnp = nsnp,
    beta = b,
    se = se,
    beta_lci95 = beta_lci95,
    beta_uci95 = beta_uci95,
    OR = OR,
    OR_lci95 = OR_lci95,
    OR_uci95 = OR_uci95,
    p_value = pval,
    FDR_family = FDR_family,
    FDR_by_priority = FDR_by_priority,
    mean_F = mean_F,
    min_F = min_F,
    weak_iv_warning = weak_iv_warning,
    sample_overlap_warning = likely_sample_overlap_warning,
    exploratory_warning = hcc_or_cancer_exploratory_warning
  )

write_csv(mr_manuscript, file.path(RESULT_DIR, "09_UVMR_main_results_for_manuscript.csv"))


############################################################
# 8. Optional MVMR
############################################################

get_covar_ids_by_names <- function(names_vec) {
  covar_cfg %>%
    filter(trait_name %in% names_vec) %>%
    pull(id) %>%
    unique()
}

mvmr_sets <- list(
  BMI = c("BMI"),
  BMI_T2D = c("BMI", "Type 2 diabetes"),
  BMI_lipids = c("BMI", "Triglycerides", "HDL cholesterol", "LDL cholesterol")
)

run_mvmr_one <- function(exposure_row, outcome_row, covariate_names, set_name) {

  cov_ids <- get_covar_ids_by_names(covariate_names)
  cov_names_available <- covar_cfg %>%
    filter(id %in% cov_ids) %>%
    pull(trait_name) %>%
    unique()

  if (length(cov_ids) == 0) {
    return(tibble(
      exposure_id_config = exposure_row$id,
      exposure_name_config = exposure_row$trait_name,
      outcome_id_config = outcome_row$id,
      outcome_name_config = outcome_row$trait_name,
      mvmr_set = set_name,
      status = "no covariate IDs available"
    ))
  }

  exposure_ids <- c(exposure_row$id, cov_ids)

  message("\n===== MVMR: ", exposure_row$trait_name, " + ", paste(covariate_names, collapse = " + "),
          " -> ", outcome_row$trait_name, " =====")

  out <- tryCatch({
    mv_exp <- TwoSampleMR::mv_extract_exposures(
      exposure_ids,
      clump_r2 = CLUMP_R2,
      clump_kb = CLUMP_KB,
      pval_threshold = P_IV_MAIN
    )

    mv_out <- TwoSampleMR::extract_outcome_data(
      snps = unique(mv_exp$SNP),
      outcomes = outcome_row$id,
      proxies = FALSE
    )

    mvdat <- TwoSampleMR::mv_harmonise_data(
      exposure_dat = mv_exp,
      outcome_dat = mv_out
    )

    mvres <- TwoSampleMR::mv_multiple(
      mvdat,
      intercept = FALSE,
      instrument_specific = FALSE,
      pval_threshold = P_IV_MAIN,
      plots = FALSE
    )

    res <- as_tibble(mvres$result)

    res %>%
      mutate(
        exposure_id_config = exposure_row$id,
        exposure_name_config = exposure_row$trait_name,
        outcome_id_config = outcome_row$id,
        outcome_name_config = outcome_row$trait_name,
        outcome_group_config = outcome_row$trait_group,
        outcome_priority = outcome_row$priority,
        outcome_type_config = outcome_row$outcome_type,
        mvmr_set = set_name,
        covariates_requested = paste(covariate_names, collapse = "; "),
        covariates_available = paste(cov_names_available, collapse = "; "),
        status = "success"
      )
  }, error = function(e) {
    tibble(
      exposure_id_config = exposure_row$id,
      exposure_name_config = exposure_row$trait_name,
      outcome_id_config = outcome_row$id,
      outcome_name_config = outcome_row$trait_name,
      outcome_group_config = outcome_row$trait_group,
      outcome_priority = outcome_row$priority,
      outcome_type_config = outcome_row$outcome_type,
      mvmr_set = set_name,
      covariates_requested = paste(covariate_names, collapse = "; "),
      status = paste0("failed: ", e$message)
    )
  })

  out
}

mvmr_all <- tibble()

if (RUN_MVMR && nrow(covar_cfg) > 0) {

  mvmr_plan <- crossing(
    exposure_index = seq_len(nrow(exposure_cfg)),
    outcome_index = seq_len(nrow(outcome_cfg)),
    mvmr_set = names(mvmr_sets)
  )

  mvmr_all <- pmap_dfr(
    mvmr_plan,
    function(exposure_index, outcome_index, mvmr_set) {
      run_mvmr_one(
        exposure_cfg[exposure_index, ],
        outcome_cfg[outcome_index, ],
        covariate_names = mvmr_sets[[mvmr_set]],
        set_name = mvmr_set
      )
    }
  )

  if (nrow(mvmr_all) > 0) {
    # Add ORs for binary outcomes if b/se columns exist.
    if (all(c("b", "se") %in% names(mvmr_all))) {
      mvmr_all <- mvmr_all %>%
        mutate(
          OR = ifelse(outcome_type_config == "binary", exp(b), NA_real_),
          OR_lci95 = ifelse(outcome_type_config == "binary", exp(b - 1.96 * se), NA_real_),
          OR_uci95 = ifelse(outcome_type_config == "binary", exp(b + 1.96 * se), NA_real_),
          beta_lci95 = b - 1.96 * se,
          beta_uci95 = b + 1.96 * se
        )
    }
  }
}

write_csv(mvmr_all, file.path(RESULT_DIR, "10_MVMR_results.csv"))


############################################################
# 9. Simple plots
############################################################

plot_df <- mr_evidence %>%
  filter(!is.na(pval)) %>%
  mutate(
    label = paste(exposure_name_config, outcome_name_config, sep = " -> "),
    neglog10p = -log10(pval)
  )

if (nrow(plot_df) > 0) {

  p <- ggplot(plot_df, aes(x = b, y = reorder(label, b))) +
    geom_vline(xintercept = 0, linetype = 2) +
    geom_errorbarh(aes(xmin = beta_lci95, xmax = beta_uci95), height = 0.18) +
    geom_point(aes(shape = pass_family_FDR), size = 2) +
    facet_grid(outcome_priority ~ exposure_group_config, scales = "free_y", space = "free_y") +
    theme_bw(base_size = 9) +
    xlab("MR estimate (IVW, Steiger-filtered)") +
    ylab("") +
    ggtitle("MR V2: sarcopenia-related traits and liver phenotypes")

  ggsave(file.path(RESULT_DIR, "11_MR_V2_IVW_forest_plot.pdf"), p, width = 12, height = 8)
}


############################################################
# 10. Analysis notes
############################################################

notes <- c(
  "MR V2 pipeline completed.",
  "",
  "Recommended interpretation hierarchy:",
  "1. Use 08_UVMR_IVW_main_Steiger_filtered_FDR_evidence_table.csv as the main MR evidence table.",
  "2. Treat liver enzymes and steatosis as primary outcomes.",
  "3. Treat fibrosis/cirrhosis as secondary outcomes.",
  "4. Treat HCC/liver cancer as exploratory outcomes only.",
  "5. Do not call exposure traits clinical sarcopenia; use 'sarcopenia-related traits'.",
  "6. Prioritize results that pass: IVW significance, family-level FDR, directionally consistent sensitivity methods, no strong Egger intercept, no severe MR-PRESSO outlier signal, Steiger direction, and no weak-IV warning.",
  "7. Carefully discuss sample overlap if both exposure and outcome are likely UKB-derived.",
  "",
  "Key output files:",
  "01_OpenGWAS_ID_check.csv",
  "02_instrument_QC_summary.csv",
  "03_UVMR_all_methods.csv",
  "04_UVMR_heterogeneity.csv",
  "05_UVMR_Egger_intercept_pleiotropy.csv",
  "06_UVMR_MRPRESSO.csv",
  "07_UVMR_Steiger_summary.csv",
  "08_UVMR_IVW_main_Steiger_filtered_FDR_evidence_table.csv",
  "09_UVMR_main_results_for_manuscript.csv",
  "10_MVMR_results.csv"
)

writeLines(notes, file.path(RESULT_DIR, "12_MR_V2_analysis_notes.txt"))

message("\nMR V2 pipeline completed.")
message("Results saved to: ", RESULT_DIR)
message("Please inspect:")
message("  02_instrument_QC_summary.csv")
message("  08_UVMR_IVW_main_Steiger_filtered_FDR_evidence_table.csv")
message("  09_UVMR_main_results_for_manuscript.csv")
message("  10_MVMR_results.csv")
