
############################################################
# From-scratch MR pipeline:
# Sarcopenia-related traits and liver-related phenotypes
#
# This script assumes required packages are already installed:
#   TwoSampleMR, ieugwasr, dplyr, readr, tidyr, purrr,
#   stringr, tibble, ggplot2
# Optional:
#   MRPRESSO
#
# Project folder:
#   C:/r/MR_from_scratch_sarcopenia_liver
#
# Main outputs:
#   01_OpenGWAS_candidate_IDs.csv
#   02_selected_GWAS_IDs_auto.csv
#   03_OpenGWAS_ID_check.csv
#   04_instrument_QC_summary.csv
#   05_UVMR_all_methods.csv
#   06_UVMR_heterogeneity.csv
#   07_UVMR_Egger_intercept.csv
#   08_UVMR_MRPRESSO.csv
#   09_UVMR_Steiger_summary.csv
#   10_UVMR_IVW_Steiger_filtered_FDR_evidence_table.csv
#   11_UVMR_main_results_for_manuscript.csv
#   12_MVMR_results.csv
#
# Recommended interpretation:
#   Use "genetically predicted sarcopenia-related traits",
#   not "clinical sarcopenia", for MR exposures.
############################################################


############################################################
# 0. Clear environment and basic settings
############################################################

rm(list = ls())

PROJECT_DIR <- "C:/r/MR_from_scratch_sarcopenia_liver"
RESULT_DIR  <- file.path(PROJECT_DIR, "results")
CACHE_DIR   <- file.path(PROJECT_DIR, "cache")
HARM_DIR    <- file.path(RESULT_DIR, "harmonised_pairs")
LOO_DIR     <- file.path(RESULT_DIR, "leave_one_out")

dir.create(PROJECT_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(RESULT_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(CACHE_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(HARM_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(LOO_DIR, showWarnings = FALSE, recursive = TRUE)

setwd(PROJECT_DIR)

# Core MR settings
P_IV_MAIN <- 5e-8
CLUMP_R2 <- 0.001
CLUMP_KB <- 10000
HARMONISE_ACTION <- 2
EAF_DIFF_MAX <- 0.20
MIN_SNPS_FOR_MR <- 3
MIN_SNPS_FOR_PRESSO <- 4

# Recommended: run MR first; MVMR can be slower.
RUN_UVMR <- TRUE
RUN_MVMR <- TRUE
RUN_MRPRESSO <- TRUE
RUN_LEAVE_ONE_OUT <- TRUE

# If you want to manually force specific IDs, put them here.
# Leave as NA to use the automatic selection from OpenGWAS search.
MANUAL_ID_OVERRIDE <- tibble::tribble(
  ~trait_key, ~manual_id,
  "BMI", "ieu-a-2",
  "Hepatocellular carcinoma", "ieu-b-4953"
)


############################################################
# 1. Load packages; do not install
############################################################

required_pkgs <- c(
  "TwoSampleMR", "ieugwasr",
  "dplyr", "readr", "tidyr", "purrr", "stringr",
  "tibble", "ggplot2"
)

missing_pkgs <- required_pkgs[!sapply(required_pkgs, requireNamespace, quietly = TRUE)]

if (length(missing_pkgs) > 0) {
  stop("Missing packages: ", paste(missing_pkgs, collapse = ", "),
       "\nPlease install them before running this script.")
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

message("Checking OpenGWAS JWT authentication...")
print(ieugwasr::user())


############################################################
# 2. Define trait search plan
############################################################

trait_plan <- tibble::tribble(
  ~role, ~trait_group, ~trait_key, ~query_label, ~keywords, ~priority, ~outcome_type, ~sample_overlap_flag, ~selection_note,

  # Exposures: sarcopenia-related traits
  "exposure", "muscle_strength", "Grip strength", "Grip strength", "grip strength|hand grip|handgrip", "primary", "", "possible_UKB", "Muscle strength proxy; not clinical sarcopenia.",
  "exposure", "muscle_mass", "Appendicular lean mass", "Appendicular lean mass", "appendicular lean mass|appendicular lean|limb lean mass|leg lean mass|arm lean mass", "primary", "", "possible_UKB", "Muscle mass proxy.",
  "exposure", "muscle_mass", "Fat-free mass", "Fat-free mass", "fat-free mass|fat free mass|whole body fat-free mass|lean mass", "secondary", "", "possible_UKB", "Sensitivity muscle-mass proxy.",
  "exposure", "physical_performance", "Walking pace", "Walking pace", "walking pace|usual walking pace", "secondary", "", "possible_UKB", "Physical performance proxy.",

  # Primary outcomes
  "outcome", "liver_enzyme_primary", "Alanine aminotransferase", "Alanine aminotransferase", "alanine aminotransferase|\\bALT\\b|30620", "primary", "continuous", "possible_UKB", "Primary liver enzyme.",
  "outcome", "liver_enzyme_primary", "Aspartate aminotransferase", "Aspartate aminotransferase", "aspartate aminotransferase|\\bAST\\b|30650", "primary", "continuous", "possible_UKB", "Primary liver enzyme.",
  "outcome", "liver_enzyme_primary", "Gamma-glutamyl transferase", "Gamma-glutamyl transferase", "gamma glutamyl|gamma-glutamyl|\\bGGT\\b|30730", "primary", "continuous", "possible_UKB", "Primary metabolic/cholestatic liver enzyme.",
  "outcome", "liver_enzyme_primary", "Alkaline phosphatase", "Alkaline phosphatase", "alkaline phosphatase|\\bALP\\b|30610", "primary", "continuous", "possible_UKB", "Primary cholestatic enzyme.",
  "outcome", "steatosis_primary", "NAFLD", "NAFLD", "NAFLD|non-alcoholic fatty liver|nonalcoholic fatty liver|fatty liver|MASLD", "primary", "binary", "prefer_non_UKB", "Primary steatosis phenotype.",

  # Secondary outcomes
  "outcome", "fibrosis_cirrhosis_secondary", "Liver fibrosis", "Liver fibrosis", "liver fibrosis|hepatic fibrosis|fibrosis", "secondary", "binary", "prefer_non_UKB", "Secondary progression phenotype.",
  "outcome", "fibrosis_cirrhosis_secondary", "Liver cirrhosis", "Liver cirrhosis", "liver cirrhosis|hepatic cirrhosis|cirrhosis", "secondary", "binary", "prefer_non_UKB", "Secondary progression phenotype.",

  # Exploratory outcomes
  "outcome", "cancer_exploratory", "Hepatocellular carcinoma", "Hepatocellular carcinoma", "hepatocellular carcinoma|liver cell carcinoma|\\bHCC\\b", "exploratory", "binary", "prefer_non_UKB", "Exploratory only.",
  "outcome", "cancer_exploratory", "Liver and intrahepatic bile duct cancer", "Liver and intrahepatic bile duct cancer", "liver and intrahepatic|intrahepatic bile duct|liver cancer", "exploratory", "binary", "prefer_non_UKB", "Broad cancer endpoint; not pure HCC.",

  # MVMR covariates
  "mvmr_covariate", "adiposity", "BMI", "Body mass index", "body mass index|\\bBMI\\b", "covariate", "", "possible_UKB", "Main MVMR covariate.",
  "mvmr_covariate", "diabetes", "Type 2 diabetes", "Type 2 diabetes", "type 2 diabetes|T2D|diabetes mellitus type 2", "covariate", "", "prefer_non_UKB", "MVMR covariate.",
  "mvmr_covariate", "lipids", "Triglycerides", "Triglycerides", "triglycerides|triglyceride", "covariate", "", "possible_UKB", "MVMR lipid covariate.",
  "mvmr_covariate", "lipids", "HDL cholesterol", "HDL cholesterol", "HDL cholesterol|high density lipoprotein", "covariate", "", "possible_UKB", "MVMR lipid covariate.",
  "mvmr_covariate", "lipids", "LDL cholesterol", "LDL cholesterol", "LDL cholesterol|low density lipoprotein", "covariate", "", "possible_UKB", "MVMR lipid covariate."
)

write_csv(trait_plan, file.path(PROJECT_DIR, "00_trait_search_plan.csv"))


############################################################
# 3. Search OpenGWAS IDs and auto-select
############################################################

message("Downloading available OpenGWAS outcomes. This may take a while...")
ao <- TwoSampleMR::available_outcomes() %>% as_tibble()

score_candidates <- function(df, trait_key, role, keywords) {

  # Basic penalties to reduce clearly irrelevant traits.
  bad_pattern <- "maternal|paternal|father|mother|sibling|childhood|medication|drug|medicines|dietary|food|job|occupation"

  df %>%
    mutate(
      trait_lower = tolower(trait),
      id_lower = tolower(id),
      author_lower = tolower(author),
      sample_size_clean = ifelse(is.na(sample_size), 0, sample_size),
      ncase_clean = ifelse(is.na(ncase), 0, ncase),
      score = 0,
      score = score + log10(sample_size_clean + 1),
      score = score + log10(ncase_clean + 1),
      score = score + ifelse(str_detect(trait_lower, regex(trait_key, ignore_case = TRUE)), 4, 0),
      score = score + ifelse(str_detect(trait_lower, regex(keywords, ignore_case = TRUE)), 2, 0),
      score = score + ifelse(role == "outcome" & str_detect(id_lower, "finn|finngen"), 1, 0),
      score = score + ifelse(str_detect(trait_lower, bad_pattern), -3, 0),
      score = score + ifelse(str_detect(trait_lower, "male|female|men|women"), -0.5, 0)
    ) %>%
    arrange(desc(score), desc(sample_size_clean), desc(ncase_clean))
}

search_candidates_one <- function(row) {

  pattern <- row$keywords

  raw <- ao %>%
    filter(
      str_detect(tolower(trait), regex(pattern, ignore_case = TRUE)) |
        str_detect(tolower(id), regex(pattern, ignore_case = TRUE))
    )

  if (nrow(raw) == 0) {
    return(tibble(
      role = row$role,
      trait_group = row$trait_group,
      trait_key = row$trait_key,
      query_label = row$query_label,
      id = NA_character_,
      trait = NA_character_,
      sample_size = NA_real_,
      ncase = NA_real_,
      ncontrol = NA_real_,
      population = NA_character_,
      author = NA_character_,
      year = NA_real_,
      category = NA_character_,
      subcategory = NA_character_,
      consortium = NA_character_,
      unit = NA_character_,
      pmid = NA_real_,
      priority = row$priority,
      outcome_type = row$outcome_type,
      sample_overlap_flag = row$sample_overlap_flag,
      selection_note = row$selection_note,
      score = NA_real_
    ))
  }

  scored <- score_candidates(raw, row$trait_key, row$role, row$keywords)

  scored %>%
    mutate(
      role = row$role,
      trait_group = row$trait_group,
      trait_key = row$trait_key,
      query_label = row$query_label,
      priority = row$priority,
      outcome_type = row$outcome_type,
      sample_overlap_flag = row$sample_overlap_flag,
      selection_note = row$selection_note
    ) %>%
    select(
      role, trait_group, trait_key, query_label,
      id, trait, sample_size, ncase, ncontrol, population, author, year,
      category, subcategory, consortium, unit, pmid,
      priority, outcome_type, sample_overlap_flag, selection_note, score
    ) %>%
    slice_head(n = 30)
}

candidate_ids <- purrr::map_dfr(seq_len(nrow(trait_plan)), function(i) {
  search_candidates_one(trait_plan[i, ])
})

write_csv(candidate_ids, file.path(RESULT_DIR, "01_OpenGWAS_candidate_IDs.csv"))

# Auto-select the top candidate for each trait key.
selected_auto <- candidate_ids %>%
  filter(!is.na(id), id != "") %>%
  group_by(role, trait_group, trait_key) %>%
  arrange(desc(score), desc(sample_size), desc(ncase)) %>%
  slice_head(n = 1) %>%
  ungroup()

# Apply manual overrides if provided.
selected_auto <- selected_auto %>%
  left_join(MANUAL_ID_OVERRIDE, by = "trait_key") %>%
  mutate(
    id_auto = id,
    id = ifelse(!is.na(manual_id) & manual_id != "", manual_id, id_auto),
    selection_mode = ifelse(!is.na(manual_id) & manual_id != "", "manual_override", "auto_top_scored")
  ) %>%
  select(-manual_id)

write_csv(selected_auto, file.path(RESULT_DIR, "02_selected_GWAS_IDs_auto.csv"))

message("Candidate and auto-selected IDs saved.")
message("Please inspect these files if needed:")
message(file.path(RESULT_DIR, "01_OpenGWAS_candidate_IDs.csv"))
message(file.path(RESULT_DIR, "02_selected_GWAS_IDs_auto.csv"))

# Use selected IDs directly for analysis.
cfg <- selected_auto %>%
  filter(!is.na(id), id != "") %>%
  transmute(
    role, trait_group, trait_name = trait_key, id, priority,
    outcome_type, sample_overlap_flag, notes = selection_note,
    selected_trait_from_opengwas = trait,
    selection_mode
  )

write_csv(cfg, file.path(RESULT_DIR, "02b_config_used_for_analysis.csv"))

exposure_cfg <- cfg %>% filter(role == "exposure")
outcome_cfg  <- cfg %>% filter(role == "outcome")
covar_cfg    <- cfg %>% filter(role == "mvmr_covariate")

if (nrow(exposure_cfg) == 0) stop("No exposure IDs selected.")
if (nrow(outcome_cfg) == 0) stop("No outcome IDs selected.")


############################################################
# 4. Check selected GWAS IDs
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
write_csv(id_check, file.path(RESULT_DIR, "03_OpenGWAS_ID_check.csv"))

bad_ids <- id_check %>% filter(available == FALSE) %>% pull(id_checked) %>% unique()

if (length(bad_ids) > 0) {
  warning("Unavailable selected IDs will be removed: ", paste(bad_ids, collapse = ", "))
  cfg <- cfg %>% filter(!id %in% bad_ids)
  exposure_cfg <- cfg %>% filter(role == "exposure")
  outcome_cfg  <- cfg %>% filter(role == "outcome")
  covar_cfg    <- cfg %>% filter(role == "mvmr_covariate")
}


############################################################
# 5. Core helper functions
############################################################

safe_file_name <- function(x) {
  x %>%
    stringr::str_replace_all("[^A-Za-z0-9_\\-]+", "_") %>%
    stringr::str_sub(1, 120)
}

hash_snps <- function(snps) {
  u <- sort(unique(snps))
  x <- paste(u, collapse = "_")
  paste0("n", length(u), "_", abs(sum(utf8ToInt(x))) %% 100000000)
}

extract_or_cache_instruments <- function(exposure_id) {
  cache_file <- file.path(CACHE_DIR, paste0("instruments_", safe_file_name(exposure_id), "_p5e8.rds"))
  if (file.exists(cache_file)) return(readRDS(cache_file))

  message("Extracting instruments: ", exposure_id)

  out <- tryCatch({
    TwoSampleMR::extract_instruments(
      outcomes = exposure_id,
      p1 = P_IV_MAIN,
      clump = TRUE,
      r2 = CLUMP_R2,
      kb = CLUMP_KB
    )
  }, error = function(e) {
    message("Instrument extraction failed: ", exposure_id, " | ", e$message)
    NULL
  })

  if (!is.null(out)) saveRDS(out, cache_file)
  out
}

extract_or_cache_outcome <- function(snps, outcome_id) {
  cache_file <- file.path(CACHE_DIR, paste0("outcome_", safe_file_name(outcome_id), "_", hash_snps(snps), ".rds"))
  if (file.exists(cache_file)) return(readRDS(cache_file))

  message("Extracting outcome: ", outcome_id, " | SNPs: ", length(unique(snps)))

  out <- tryCatch({
    TwoSampleMR::extract_outcome_data(
      snps = unique(snps),
      outcomes = outcome_id,
      proxies = FALSE
    )
  }, error = function(e) {
    message("Outcome extraction failed: ", outcome_id, " | ", e$message)
    NULL
  })

  if (!is.null(out)) saveRDS(out, cache_file)
  out
}

harmonise_qc <- function(exp_dat, out_dat, exp_row, out_row) {
  if (is.null(exp_dat) || is.null(out_dat)) return(NULL)
  if (nrow(exp_dat) == 0 || nrow(out_dat) == 0) return(NULL)

  h <- tryCatch({
    TwoSampleMR::harmonise_data(exp_dat, out_dat, action = HARMONISE_ACTION)
  }, error = function(e) {
    message("Harmonisation failed: ", e$message)
    NULL
  })

  if (is.null(h) || nrow(h) == 0) return(NULL)

  if ("mr_keep" %in% names(h)) {
    h <- h %>% filter(mr_keep == TRUE)
  }

  h <- h %>%
    mutate(
      exposure_trait_group = exp_row$trait_group,
      exposure_trait_name_config = exp_row$trait_name,
      outcome_trait_group = out_row$trait_group,
      outcome_trait_name_config = out_row$trait_name,
      outcome_priority = out_row$priority,
      outcome_type_config = out_row$outcome_type,
      sample_overlap_flag = paste(exp_row$sample_overlap_flag, out_row$sample_overlap_flag, sep = " | "),
      F_stat = (beta.exposure / se.exposure)^2
    )

  # EAF mismatch filter
  if (all(c("eaf.exposure", "eaf.outcome") %in% names(h))) {
    h <- h %>%
      mutate(
        eaf_diff = abs(eaf.exposure - eaf.outcome),
        eaf_keep = is.na(eaf_diff) | eaf_diff <= EAF_DIFF_MAX
      ) %>%
      filter(eaf_keep == TRUE)
  } else {
    h$eaf_diff <- NA_real_
    h$eaf_keep <- NA
  }

  h
}

safe_steiger <- function(h) {
  tryCatch({
    TwoSampleMR::steiger_filtering(h)
  }, error = function(e) {
    h$steiger_dir <- NA
    h$steiger_pval <- NA_real_
    h$steiger_error <- e$message
    h
  })
}

run_mr_core <- function(h, analysis_set) {
  if (is.null(h) || nrow(h) < MIN_SNPS_FOR_MR) return(tibble())

  methods <- c("mr_ivw_mre", "mr_weighted_median", "mr_egger_regression", "mr_weighted_mode")

  out <- tryCatch({
    TwoSampleMR::mr(h, method_list = methods)
  }, error = function(e) {
    message("MR failed: ", e$message)
    tibble()
  })

  if (nrow(out) == 0) return(tibble())

  out %>%
    as_tibble() %>%
    mutate(
      analysis_set = analysis_set,
      nsnp_qc = length(unique(h$SNP)),
      mean_F = mean(h$F_stat, na.rm = TRUE),
      min_F = min(h$F_stat, na.rm = TRUE),
      weak_iv_flag = min_F < 10
    )
}

run_heterogeneity <- function(h, analysis_set) {
  if (is.null(h) || nrow(h) < MIN_SNPS_FOR_MR) return(tibble())
  tryCatch({
    TwoSampleMR::mr_heterogeneity(h) %>% as_tibble() %>% mutate(analysis_set = analysis_set)
  }, error = function(e) {
    tibble(analysis_set = analysis_set, error = e$message)
  })
}

run_pleiotropy <- function(h, analysis_set) {
  if (is.null(h) || nrow(h) < 3) return(tibble())
  tryCatch({
    TwoSampleMR::mr_pleiotropy_test(h) %>% as_tibble() %>% mutate(analysis_set = analysis_set)
  }, error = function(e) {
    tibble(analysis_set = analysis_set, error = e$message)
  })
}

run_presso <- function(h, analysis_set) {
  if (!RUN_MRPRESSO || !has_mrpresso) return(tibble())
  if (is.null(h) || nrow(h) < MIN_SNPS_FOR_PRESSO) return(tibble())

  dat <- h %>%
    select(SNP, beta.exposure, beta.outcome, se.exposure, se.outcome) %>%
    filter(
      !is.na(beta.exposure), !is.na(beta.outcome),
      !is.na(se.exposure), !is.na(se.outcome)
    )

  if (nrow(dat) < MIN_SNPS_FOR_PRESSO) return(tibble())

  tryCatch({
    pr <- MRPRESSO::mr_presso(
      BetaOutcome = "beta.outcome",
      BetaExposure = "beta.exposure",
      SdOutcome = "se.outcome",
      SdExposure = "se.exposure",
      OUTLIERtest = TRUE,
      DISTORTIONtest = TRUE,
      data = dat,
      NbDistribution = 1000,
      SignifThreshold = 0.05
    )

    global_p <- suppressWarnings(as.numeric(pr$`MR-PRESSO results`$`Global Test`$Pvalue))
    n_out <- ifelse(is.null(pr$`MR-PRESSO results`$`Outlier Test`), 0, nrow(pr$`MR-PRESSO results`$`Outlier Test`))

    tibble(analysis_set = analysis_set, presso_global_p = global_p, presso_n_outliers = n_out, presso_status = "success")
  }, error = function(e) {
    tibble(analysis_set = analysis_set, presso_global_p = NA_real_, presso_n_outliers = NA_integer_, presso_status = paste0("failed: ", e$message))
  })
}

add_meta <- function(x, exp_row, out_row) {
  if (is.null(x) || nrow(x) == 0) return(tibble())
  x %>%
    mutate(
      exposure_id_config = exp_row$id,
      exposure_name_config = exp_row$trait_name,
      exposure_group_config = exp_row$trait_group,
      outcome_id_config = out_row$id,
      outcome_name_config = out_row$trait_name,
      outcome_group_config = out_row$trait_group,
      outcome_priority = out_row$priority,
      outcome_type_config = out_row$outcome_type,
      sample_overlap_flag = paste(exp_row$sample_overlap_flag, out_row$sample_overlap_flag, sep = " | ")
    )
}


############################################################
# 6. Univariable MR
############################################################

run_one_pair <- function(exp_row, out_row) {

  pair_tag <- paste(exp_row$trait_name, out_row$trait_name, exp_row$id, out_row$id, sep = "__")
  message("\n===== ", exp_row$trait_name, " -> ", out_row$trait_name, " =====")

  exp_dat <- extract_or_cache_instruments(exp_row$id)

  if (is.null(exp_dat) || nrow(exp_dat) == 0) {
    return(list(
      instrument_qc = tibble(
        exposure_name_config = exp_row$trait_name,
        outcome_name_config = out_row$trait_name,
        exposure_id_config = exp_row$id,
        outcome_id_config = out_row$id,
        n_instruments_raw = 0,
        n_harmonised = 0,
        n_steiger = 0,
        mean_F = NA_real_,
        min_F = NA_real_,
        status = "no instruments"
      ),
      mr = tibble(), heterogeneity = tibble(), pleiotropy = tibble(), presso = tibble(), steiger = tibble()
    ))
  }

  out_dat <- extract_or_cache_outcome(exp_dat$SNP, out_row$id)
  h <- harmonise_qc(exp_dat, out_dat, exp_row, out_row)

  if (is.null(h) || nrow(h) == 0) {
    return(list(
      instrument_qc = tibble(
        exposure_name_config = exp_row$trait_name,
        outcome_name_config = out_row$trait_name,
        exposure_id_config = exp_row$id,
        outcome_id_config = out_row$id,
        n_instruments_raw = nrow(exp_dat),
        n_harmonised = 0,
        n_steiger = 0,
        mean_F = NA_real_,
        min_F = NA_real_,
        status = "no harmonised SNPs after QC"
      ),
      mr = tibble(), heterogeneity = tibble(), pleiotropy = tibble(), presso = tibble(), steiger = tibble()
    ))
  }

  h <- safe_steiger(h)

  h_steiger <- h
  if ("steiger_dir" %in% names(h_steiger) && any(!is.na(h_steiger$steiger_dir))) {
    h_steiger <- h_steiger %>% filter(is.na(steiger_dir) | steiger_dir == TRUE)
  }

  write_csv(h, file.path(HARM_DIR, paste0("harmonised_", safe_file_name(pair_tag), ".csv")))

  qc <- tibble(
    exposure_name_config = exp_row$trait_name,
    outcome_name_config = out_row$trait_name,
    exposure_id_config = exp_row$id,
    outcome_id_config = out_row$id,
    exposure_group_config = exp_row$trait_group,
    outcome_group_config = out_row$trait_group,
    outcome_priority = out_row$priority,
    n_instruments_raw = nrow(exp_dat),
    n_harmonised = nrow(h),
    n_steiger = nrow(h_steiger),
    mean_F = mean(h$F_stat, na.rm = TRUE),
    min_F = min(h$F_stat, na.rm = TRUE),
    n_F_lt10 = sum(h$F_stat < 10, na.rm = TRUE),
    n_steiger_wrong = ifelse("steiger_dir" %in% names(h), sum(h$steiger_dir == FALSE, na.rm = TRUE), NA_integer_),
    status = "success"
  )

  steig <- h %>%
    summarise(
      n_total = n(),
      n_steiger_true = ifelse("steiger_dir" %in% names(.), sum(steiger_dir == TRUE, na.rm = TRUE), NA_integer_),
      n_steiger_false = ifelse("steiger_dir" %in% names(.), sum(steiger_dir == FALSE, na.rm = TRUE), NA_integer_),
      n_steiger_na = ifelse("steiger_dir" %in% names(.), sum(is.na(steiger_dir)), NA_integer_)
    ) %>%
    mutate(
      exposure_name_config = exp_row$trait_name,
      outcome_name_config = out_row$trait_name,
      exposure_id_config = exp_row$id,
      outcome_id_config = out_row$id
    )

  mr_raw <- run_mr_core(h, "harmonised_QC") %>% add_meta(exp_row, out_row)
  mr_steiger <- run_mr_core(h_steiger, "steiger_filtered") %>% add_meta(exp_row, out_row)

  het_raw <- run_heterogeneity(h, "harmonised_QC") %>% add_meta(exp_row, out_row)
  het_steiger <- run_heterogeneity(h_steiger, "steiger_filtered") %>% add_meta(exp_row, out_row)

  pleio_raw <- run_pleiotropy(h, "harmonised_QC") %>% add_meta(exp_row, out_row)
  pleio_steiger <- run_pleiotropy(h_steiger, "steiger_filtered") %>% add_meta(exp_row, out_row)

  presso_raw <- run_presso(h, "harmonised_QC") %>% add_meta(exp_row, out_row)
  presso_steiger <- run_presso(h_steiger, "steiger_filtered") %>% add_meta(exp_row, out_row)

  if (RUN_LEAVE_ONE_OUT && nrow(h_steiger) >= 4) {
    loo <- tryCatch({
      TwoSampleMR::mr_leaveoneout(h_steiger) %>% as_tibble()
    }, error = function(e) tibble(error = e$message))
    write_csv(loo, file.path(LOO_DIR, paste0("leave_one_out_", safe_file_name(pair_tag), ".csv")))
  }

  list(
    instrument_qc = qc,
    mr = bind_rows(mr_raw, mr_steiger),
    heterogeneity = bind_rows(het_raw, het_steiger),
    pleiotropy = bind_rows(pleio_raw, pleio_steiger),
    presso = bind_rows(presso_raw, presso_steiger),
    steiger = steig
  )
}

if (RUN_UVMR) {

  pair_grid <- crossing(
    exposure_index = seq_len(nrow(exposure_cfg)),
    outcome_index = seq_len(nrow(outcome_cfg))
  )

  all_res <- pmap(
    pair_grid,
    function(exposure_index, outcome_index) {
      run_one_pair(exposure_cfg[exposure_index, ], outcome_cfg[outcome_index, ])
    }
  )

  instrument_qc <- map_dfr(all_res, "instrument_qc")
  mr_all <- map_dfr(all_res, "mr")
  heterogeneity_all <- map_dfr(all_res, "heterogeneity")
  pleiotropy_all <- map_dfr(all_res, "pleiotropy")
  presso_all <- map_dfr(all_res, "presso")
  steiger_all <- map_dfr(all_res, "steiger")

  write_csv(instrument_qc, file.path(RESULT_DIR, "04_instrument_QC_summary.csv"))
  write_csv(mr_all, file.path(RESULT_DIR, "05_UVMR_all_methods.csv"))
  write_csv(heterogeneity_all, file.path(RESULT_DIR, "06_UVMR_heterogeneity.csv"))
  write_csv(pleiotropy_all, file.path(RESULT_DIR, "07_UVMR_Egger_intercept.csv"))
  write_csv(presso_all, file.path(RESULT_DIR, "08_UVMR_MRPRESSO.csv"))
  write_csv(steiger_all, file.path(RESULT_DIR, "09_UVMR_Steiger_summary.csv"))

  evidence <- mr_all %>%
    filter(
      str_detect(method, "Inverse variance weighted"),
      analysis_set == "steiger_filtered"
    ) %>%
    mutate(
      outcome_family_for_fdr = paste(outcome_priority, outcome_group_config, sep = "_"),
      beta_lci95 = b - 1.96 * se,
      beta_uci95 = b + 1.96 * se,
      OR = ifelse(outcome_type_config == "binary", exp(b), NA_real_),
      OR_lci95 = ifelse(outcome_type_config == "binary", exp(beta_lci95), NA_real_),
      OR_uci95 = ifelse(outcome_type_config == "binary", exp(beta_uci95), NA_real_)
    ) %>%
    group_by(outcome_family_for_fdr) %>%
    mutate(FDR_family = p.adjust(pval, method = "fdr")) %>%
    ungroup() %>%
    group_by(outcome_priority) %>%
    mutate(FDR_priority = p.adjust(pval, method = "fdr")) %>%
    ungroup() %>%
    mutate(
      pass_nominal = pval < 0.05,
      pass_family_FDR = FDR_family < 0.05,
      sample_overlap_warning = str_detect(sample_overlap_flag, "UKB"),
      exploratory_warning = outcome_priority == "exploratory"
    )

  write_csv(evidence, file.path(RESULT_DIR, "10_UVMR_IVW_Steiger_filtered_FDR_evidence_table.csv"))

  manuscript <- evidence %>%
    transmute(
      exposure = exposure_name_config,
      exposure_group = exposure_group_config,
      outcome = outcome_name_config,
      outcome_group = outcome_group_config,
      priority = outcome_priority,
      nsnp = nsnp,
      beta = b,
      se = se,
      beta_lci95,
      beta_uci95,
      OR,
      OR_lci95,
      OR_uci95,
      p_value = pval,
      FDR_family,
      FDR_priority,
      mean_F,
      min_F,
      weak_iv_flag,
      sample_overlap_warning,
      exploratory_warning
    )

  write_csv(manuscript, file.path(RESULT_DIR, "11_UVMR_main_results_for_manuscript.csv"))
}


############################################################
# 7. MVMR sensitivity analysis
############################################################

get_covar_ids <- function(names_vec) {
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

run_mvmr_one <- function(exp_row, out_row, cov_names, set_name) {

  cov_ids <- get_covar_ids(cov_names)

  if (length(cov_ids) == 0) {
    return(tibble(
      exposure = exp_row$trait_name,
      outcome = out_row$trait_name,
      mvmr_set = set_name,
      status = "no covariate IDs"
    ))
  }

  exposure_ids <- c(exp_row$id, cov_ids)

  message("\nMVMR: ", exp_row$trait_name, " + ", paste(cov_names, collapse = " + "), " -> ", out_row$trait_name)

  tryCatch({
    mv_exp <- TwoSampleMR::mv_extract_exposures(
      exposure_ids,
      clump_r2 = CLUMP_R2,
      clump_kb = CLUMP_KB,
      pval_threshold = P_IV_MAIN
    )

    mv_out <- TwoSampleMR::extract_outcome_data(
      snps = unique(mv_exp$SNP),
      outcomes = out_row$id,
      proxies = FALSE
    )

    mvdat <- TwoSampleMR::mv_harmonise_data(mv_exp, mv_out)

    mvres <- TwoSampleMR::mv_multiple(
      mvdat,
      intercept = FALSE,
      instrument_specific = FALSE,
      pval_threshold = P_IV_MAIN,
      plots = FALSE
    )

    as_tibble(mvres$result) %>%
      mutate(
        exposure_target = exp_row$trait_name,
        outcome = out_row$trait_name,
        outcome_group = out_row$trait_group,
        outcome_priority = out_row$priority,
        outcome_type = out_row$outcome_type,
        mvmr_set = set_name,
        covariates = paste(cov_names, collapse = "; "),
        status = "success",
        OR = ifelse(outcome_type == "binary", exp(b), NA_real_),
        OR_lci95 = ifelse(outcome_type == "binary", exp(b - 1.96 * se), NA_real_),
        OR_uci95 = ifelse(outcome_type == "binary", exp(b + 1.96 * se), NA_real_)
      )
  }, error = function(e) {
    tibble(
      exposure_target = exp_row$trait_name,
      outcome = out_row$trait_name,
      mvmr_set = set_name,
      covariates = paste(cov_names, collapse = "; "),
      status = paste0("failed: ", e$message)
    )
  })
}

mvmr_results <- tibble()

if (RUN_MVMR && nrow(covar_cfg) > 0) {

  # Keep MVMR mainly for primary outcomes to reduce runtime.
  outcome_mvmr_cfg <- outcome_cfg %>%
    filter(priority == "primary")

  mvmr_plan <- crossing(
    exposure_index = seq_len(nrow(exposure_cfg)),
    outcome_index = seq_len(nrow(outcome_mvmr_cfg)),
    mvmr_set = names(mvmr_sets)
  )

  mvmr_results <- pmap_dfr(
    mvmr_plan,
    function(exposure_index, outcome_index, mvmr_set) {
      run_mvmr_one(
        exposure_cfg[exposure_index, ],
        outcome_mvmr_cfg[outcome_index, ],
        mvmr_sets[[mvmr_set]],
        mvmr_set
      )
    }
  )
}

write_csv(mvmr_results, file.path(RESULT_DIR, "12_MVMR_results.csv"))


############################################################
# 8. Simple plot
############################################################

plot_file <- file.path(RESULT_DIR, "13_MR_IVW_primary_secondary_exploratory_forest.pdf")

if (file.exists(file.path(RESULT_DIR, "10_UVMR_IVW_Steiger_filtered_FDR_evidence_table.csv"))) {

  ev <- read_csv(file.path(RESULT_DIR, "10_UVMR_IVW_Steiger_filtered_FDR_evidence_table.csv"), show_col_types = FALSE)

  plot_df <- ev %>%
    filter(!is.na(b), !is.na(se)) %>%
    mutate(
      label = paste(exposure_name_config, outcome_name_config, sep = " -> "),
      label = stringr::str_trunc(label, 80)
    )

  if (nrow(plot_df) > 0) {
    p <- ggplot(plot_df, aes(x = b, y = reorder(label, b))) +
      geom_vline(xintercept = 0, linetype = 2) +
      geom_errorbarh(aes(xmin = beta_lci95, xmax = beta_uci95), height = 0.16) +
      geom_point(aes(shape = pass_family_FDR), size = 2) +
      facet_grid(outcome_priority ~ exposure_group_config, scales = "free_y", space = "free_y") +
      theme_bw(base_size = 8) +
      xlab("MR estimate, IVW, Steiger-filtered") +
      ylab("") +
      ggtitle("Sarcopenia-related traits and liver phenotypes")

    ggsave(plot_file, p, width = 12, height = 8)
  }
}


############################################################
# 9. Notes
############################################################

notes <- c(
  "From-scratch MR pipeline completed.",
  "",
  "Interpretation rules:",
  "1. Exposures are sarcopenia-related traits, not clinical sarcopenia.",
  "2. Primary outcomes: liver enzymes and NAFLD/steatosis.",
  "3. Secondary outcomes: fibrosis/cirrhosis.",
  "4. Exploratory outcomes: HCC or broad liver cancer endpoints.",
  "5. Main evidence table: 10_UVMR_IVW_Steiger_filtered_FDR_evidence_table.csv.",
  "6. Manuscript table: 11_UVMR_main_results_for_manuscript.csv.",
  "7. Check instrument quality in 04_instrument_QC_summary.csv before interpreting.",
  "8. Results involving likely UKB exposure + UKB outcome should be discussed as having potential sample-overlap risk.",
  "9. Results that lose signal after MVMR adjustment may be adiposity- or diabetes-mediated/confounded.",
  "",
  "Key output files:",
  "01_OpenGWAS_candidate_IDs.csv",
  "02_selected_GWAS_IDs_auto.csv",
  "03_OpenGWAS_ID_check.csv",
  "04_instrument_QC_summary.csv",
  "05_UVMR_all_methods.csv",
  "06_UVMR_heterogeneity.csv",
  "07_UVMR_Egger_intercept.csv",
  "08_UVMR_MRPRESSO.csv",
  "09_UVMR_Steiger_summary.csv",
  "10_UVMR_IVW_Steiger_filtered_FDR_evidence_table.csv",
  "11_UVMR_main_results_for_manuscript.csv",
  "12_MVMR_results.csv"
)

writeLines(notes, file.path(RESULT_DIR, "14_analysis_notes.txt"))

message("\nAnalysis completed.")
message("Results saved to: ", RESULT_DIR)
message("First inspect:")
message("  02_selected_GWAS_IDs_auto.csv")
message("  04_instrument_QC_summary.csv")
message("  10_UVMR_IVW_Steiger_filtered_FDR_evidence_table.csv")
message("  11_UVMR_main_results_for_manuscript.csv")
message("  12_MVMR_results.csv")
