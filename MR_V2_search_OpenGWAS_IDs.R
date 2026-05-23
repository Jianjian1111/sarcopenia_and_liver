
############################################################
# MR V2 OpenGWAS ID search helper
#
# Purpose:
#   The MR_V2 pipeline has created:
#     C:/r/MR_V2_sarcopenia_liver_process/MR_V2_trait_config.csv
#
#   This helper searches IEU OpenGWAS for candidate IDs for:
#     - sarcopenia-related traits
#     - liver enzymes
#     - steatosis / fibrosis / cancer outcomes
#     - MVMR covariates
#
# Output:
#   C:/r/MR_V2_sarcopenia_liver_process/MR_V2_OpenGWAS_candidate_IDs.csv
#   C:/r/MR_V2_sarcopenia_liver_process/MR_V2_trait_config_CURRENT.csv
#
# Run:
#   source("MR_V2_search_OpenGWAS_IDs.R")
############################################################

rm(list = ls())

PROJECT_DIR <- "C:/r/MR_V2_sarcopenia_liver_process"
CONFIG_FILE <- file.path(PROJECT_DIR, "MR_V2_trait_config.csv")
OUT_CANDIDATES <- file.path(PROJECT_DIR, "MR_V2_OpenGWAS_candidate_IDs.csv")
OUT_CURRENT_CONFIG <- file.path(PROJECT_DIR, "MR_V2_trait_config_CURRENT.csv")

if (!dir.exists(PROJECT_DIR)) {
  stop("Project folder does not exist: ", PROJECT_DIR)
}

pkgs <- c("TwoSampleMR", "ieugwasr", "dplyr", "readr", "stringr", "purrr", "tibble")
for (p in pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) {
    stop("Package not installed: ", p)
  }
}

library(TwoSampleMR)
library(ieugwasr)
library(dplyr)
library(readr)
library(stringr)
library(purrr)
library(tibble)

message("Testing OpenGWAS user authentication...")
print(ieugwasr::user())

message("Downloading available OpenGWAS outcomes. This may take a while...")
ao <- TwoSampleMR::available_outcomes() %>%
  as_tibble()

if (file.exists(CONFIG_FILE)) {
  cfg <- read_csv(CONFIG_FILE, show_col_types = FALSE)
  write_csv(cfg, OUT_CURRENT_CONFIG)
} else {
  stop("Config file not found: ", CONFIG_FILE)
}

search_one <- function(label, role, trait_group, priority, outcome_type, keywords) {

  pattern <- paste(keywords, collapse = "|")

  res <- ao %>%
    filter(
      str_detect(tolower(trait), regex(pattern, ignore_case = TRUE)) |
        str_detect(tolower(id), regex(pattern, ignore_case = TRUE))
    ) %>%
    mutate(
      query_label = label,
      role = role,
      trait_group = trait_group,
      suggested_priority = priority,
      suggested_outcome_type = outcome_type,
      score = 0,
      score = score + ifelse(!is.na(sample_size), log10(sample_size + 1), 0),
      score = score + ifelse(!is.na(ncase), log10(ncase + 1), 0),
      score = score + ifelse(str_detect(tolower(trait), regex(label, ignore_case = TRUE)), 2, 0)
    ) %>%
    arrange(desc(score), desc(sample_size), desc(ncase)) %>%
    select(
      query_label, role, trait_group, suggested_priority, suggested_outcome_type,
      id, trait, sample_size, ncase, ncontrol, population, author, year,
      category, subcategory, consortium, unit, pmid, score
    )

  res
}

queries <- list(
  list("Grip strength", "exposure", "muscle_strength", "primary", "", c("grip strength", "hand grip", "handgrip")),
  list("Low hand grip strength", "exposure", "muscle_strength", "primary", "", c("low hand grip", "low grip", "grip strength")),
  list("Appendicular lean mass", "exposure", "muscle_mass", "primary", "", c("appendicular lean mass", "appendicular lean", "limb lean mass")),
  list("Fat-free mass", "exposure", "muscle_mass", "secondary", "", c("fat-free mass", "fat free mass", "lean mass")),
  list("Walking pace", "exposure", "physical_performance", "secondary", "", c("walking pace", "usual walking pace")),
  list("Alanine aminotransferase", "outcome", "liver_enzyme_primary", "primary", "continuous", c("alanine aminotransferase", "ALT", "30620")),
  list("Aspartate aminotransferase", "outcome", "liver_enzyme_primary", "primary", "continuous", c("aspartate aminotransferase", "AST", "30650")),
  list("Gamma-glutamyl transferase", "outcome", "liver_enzyme_primary", "primary", "continuous", c("gamma glutamyl", "gamma-glutamyl", "GGT", "30730")),
  list("Alkaline phosphatase", "outcome", "liver_enzyme_primary", "primary", "continuous", c("alkaline phosphatase", "ALP", "30610")),
  list("NAFLD", "outcome", "steatosis_primary", "primary", "binary", c("NAFLD", "non-alcoholic fatty liver", "nonalcoholic fatty liver", "fatty liver", "MASLD")),
  list("Liver fibrosis", "outcome", "fibrosis_cirrhosis_secondary", "secondary", "binary", c("liver fibrosis", "hepatic fibrosis", "fibrosis")),
  list("Liver cirrhosis", "outcome", "fibrosis_cirrhosis_secondary", "secondary", "binary", c("liver cirrhosis", "hepatic cirrhosis", "cirrhosis")),
  list("Hepatocellular carcinoma", "outcome", "cancer_exploratory", "exploratory", "binary", c("hepatocellular carcinoma", "HCC", "liver cell carcinoma")),
  list("Liver and intrahepatic bile duct cancer", "outcome", "cancer_exploratory", "exploratory", "binary", c("liver and intrahepatic", "intrahepatic bile duct", "liver cancer")),
  list("BMI", "mvmr_covariate", "adiposity", "covariate", "", c("body mass index", "BMI")),
  list("Type 2 diabetes", "mvmr_covariate", "diabetes", "covariate", "", c("type 2 diabetes", "T2D", "diabetes mellitus type 2")),
  list("Triglycerides", "mvmr_covariate", "lipids", "covariate", "", c("triglycerides", "triglyceride")),
  list("HDL cholesterol", "mvmr_covariate", "lipids", "covariate", "", c("HDL cholesterol", "high density lipoprotein")),
  list("LDL cholesterol", "mvmr_covariate", "lipids", "covariate", "", c("LDL cholesterol", "low density lipoprotein"))
)

candidate_list <- purrr::map_dfr(
  queries,
  function(q) {
    search_one(
      label = q[[1]],
      role = q[[2]],
      trait_group = q[[3]],
      priority = q[[4]],
      outcome_type = q[[5]],
      keywords = q[[6]]
    ) %>%
      group_by(query_label) %>%
      slice_head(n = 20) %>%
      ungroup()
  }
)

write_csv(candidate_list, OUT_CANDIDATES)

message("Candidate IDs saved to:")
message(OUT_CANDIDATES)
message("")
message("Please open this CSV, choose suitable IDs, then paste them into:")
message(CONFIG_FILE)

candidate_list %>%
  group_by(query_label) %>%
  slice_head(n = 5) %>%
  ungroup() %>%
  select(query_label, id, trait, sample_size, ncase, population, author, year, category, score) %>%
  print(n = 100)

message("Done.")
