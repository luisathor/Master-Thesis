############################################################
# Script: build meta_input_metafor.RDS for multivariate MA
# - Uses already-fitted models_*COUNTRY*.RDS
# - Extracts:
#   * fixed-effect estimates, SE, var, OR, CIs, RQ tag
#   * full vcov of fixed effects (long format)
#   * model-level info: n_obs, groups, AIC, BIC, singular, conv_warn, R2
############################################################

#########################
# 0. Packages
#########################

library(lme4)
library(dplyr)
library(purrr)
library(tidyr)
library(stringr)
library(performance)

#########################
# 1. Paths
#########################

models_dir <- "/Users/luisa/Documents/Master Thesis/data/country_models"

#########################
# 2. Helper: extract info from ONE glmer model
#########################

extract_model_info_one <- function(mod, country, model_name) {
  # Fixed effects and vcov
  beta  <- fixef(mod)                  # fixed effects (logit scale)
  V     <- as.matrix(vcov(mod))        # vcov matrix of fixed effects
  se    <- sqrt(diag(V))               # standard errors
  var   <- diag(V)                     # variances
  N     <- nobs(mod)                   # total observations in model
  
  # ---------- fixed-effect level info (one row per term) ----------
  estimates <- tibble(
    country  = country,
    model    = model_name,
    term     = names(beta),
    estimate = as.numeric(beta),
    se       = as.numeric(se),
    var      = as.numeric(var),
    n        = N,
    scale    = "logit"                 # glmer binomial with logit link
  ) %>%
    mutate(
      study_id = paste(country, model, term, sep = "_"),
      # Odds-ratio scale for interpretation
      OR       = exp(estimate),
      ci_lo    = estimate - 1.96 * se,
      ci_hi    = estimate + 1.96 * se,
      OR_lo    = exp(ci_lo),
      OR_hi    = exp(ci_hi)
    ) %>%
    # RQ tagging – adapt these mappings if needed
    mutate(
      RQ = case_when(
        model == "m_null" ~ "RQ0_baseline_nonresponse",
        
        model == "m_pos" &
          term %in% c("(Intercept)", "GLOBAL_C", "LOCAL_C") ~
          "RQ1_item_position",
        
        model == "m_pos_gender" &
          str_detect(term, "GENDER") ~ "RQ2_gender",
        
        model == "m_full_construct" &
          str_detect(term, "FORMAT") ~ "RQ3_format",
        
        model == "m_full_construct" &
          str_detect(term, "CONSTRUCT") ~ "RQ4_construct",
        
        model == "m_gender_format" &
          str_detect(term, "GENDER:FORMAT") ~ "RQ5_gender_by_format",
        
        TRUE ~ NA_character_
      )
    )
  
  # ---------- vcov in long format (robust to colnames) ----------
  vcov_df <- as.data.frame(as.table(V))
  # Rename first three columns regardless of their original names
  names(vcov_df)[1:3] <- c("term_row", "term_col", "cov")
  
  vcov_long <- vcov_df %>%
    mutate(
      country = country,
      model   = model_name,
      .before = 1
    )
  
  # ---------- model-level info: n_obs, groups, AIC/BIC, convergence, R2 ----------
  flist <- lme4::getME(mod, "flist")
  n_studentid <- if ("STUDENTID" %in% names(flist)) nlevels(flist[["STUDENTID"]]) else NA_integer_
  n_scale     <- if ("SCALE"     %in% names(flist)) nlevels(flist[["SCALE"]])     else NA_integer_
  
  conv_msg <- summary(mod)$optinfo$conv$lme4$messages
  conv_msg <- if (is.null(conv_msg)) NA_character_ else paste(conv_msg, collapse = "; ")
  
  # Nakagawa & Schielzeth R2
  r2_vals <- tryCatch(
    performance::r2(mod),
    error = function(e) NULL
  )
  if (!is.null(r2_vals)) {
    r2_marg <- r2_vals$R2_marginal[1]
    r2_cond <- r2_vals$R2_conditional[1]
  } else {
    r2_marg <- NA_real_
    r2_cond <- NA_real_
  }
  
  model_info <- tibble(
    country       = country,
    model         = model_name,
    n_obs         = N,
    n_studentid   = n_studentid,
    n_scale       = n_scale,
    aic           = AIC(mod),
    bic           = BIC(mod),
    singular      = lme4::isSingular(mod),
    conv_warn     = conv_msg,
    r2_marginal   = r2_marg,
    r2_conditional = r2_cond
  )
  
  list(
    estimates  = estimates,
    vcov       = vcov_long,
    model_info = model_info
  )
}

#########################
# 3. List all saved models_*.RDS files
#########################

model_files <- list.files(
  path       = models_dir,
  pattern    = "^models_[a-z]{3}\\.RDS$",  # e.g., models_aut.RDS
  full.names = TRUE
)

#########################
# 4. Extract from all countries and combine
#########################

all_estimates <- list()
all_vcov      <- list()
all_modelinfo <- list()

for (f in model_files) {
  country_code <- stringr::str_match(basename(f), "^models_([a-z]{3})\\.RDS$")[, 2]
  message("Extracting results for country: ", country_code)
  
  # Each file is a list of models: m_null, m_pos, m_pos_gender, m_full_construct, m_gender_format
  mod_list <- readRDS(f)
  
  extracted <- purrr::imap(
    mod_list,
    ~ extract_model_info_one(.x, country = country_code, model_name = .y)
  )
  
  est_country  <- purrr::map(extracted, "estimates")   %>% dplyr::bind_rows()
  vcov_country <- purrr::map(extracted, "vcov")        %>% dplyr::bind_rows()
  info_country <- purrr::map(extracted, "model_info")  %>% dplyr::bind_rows()
  
  all_estimates[[country_code]] <- est_country
  all_vcov[[country_code]]      <- vcov_country
  all_modelinfo[[country_code]] <- info_country
}

estimates_meta  <- dplyr::bind_rows(all_estimates)
vcov_meta       <- dplyr::bind_rows(all_vcov)
model_info_meta <- dplyr::bind_rows(all_modelinfo)

#########################
# Add country_name to model_info_meta
#########################

country_lookup <- tibble::tibble(
  country = c(
    "aus","aut","aze","bhr",
    "bra",
    "chl","twn","civ","cyp","cze",
    "eng","fin","fra","geo",
    "hkg","hun","irn","irl","isr","ita","jpn","jor","kaz","kor",
    "kwt","lva","ltu",
    "mys","mlt",
    "mar",
    "nzl",
    "nor","omn","pse",
    "prt","qat","rom","sau",
    "sgp",
    "zaf",
    "swe","tur","are","usa","uzb",
    "aad","adu","ash"   # Abu Dhabi, Dubai, Sharjah
  ),
  country_name = c(
    "Australia","Austria","Azerbaijan","Bahrain",
    "Brazil",
    "Chile","Chinese Taipei","Cote d'Ivoire","Cyprus","Czech Republic",
    "England","Finland","France","Georgia",
    "Hong Kong SAR","Hungary","Iran, Islamic Rep. of","Ireland","Israel","Italy","Japan","Jordan","Kazakhstan","Korea, Rep. of",
    "Kuwait","Latvia","Lithuania",
    "Malaysia","Malta",
    "Morocco",
    "New Zealand",
    "Norway","Oman","Palestinian Nat'l Auth.",
    "Portugal","Qatar","Romania","Saudi Arabia",
    "Singapore",
    "South Africa",
    "Sweden","Türkiye","United Arab Emirates","United States","Uzbekistan",
    "Abu Dhabi, UAE","Dubai, UAE","Sharjah, UAE"
  )
)

model_info_meta <- model_info_meta %>%
  dplyr::left_join(country_lookup, by = "country")

# Optional check for missing mappings:
model_info_meta %>%
dplyr::filter(is.na(country_name)) %>%
dplyr::distinct(country)


#########################
# 5. Save one object for meta-analysis with metafor
#########################

meta_input <- list(
  estimates   = estimates_meta,   # per country/model/term, with SE, var, OR, CIs, RQ
  vcov        = vcov_meta,        # per country/model, term_row, term_col, cov
  model_info  = model_info_meta   # per country/model: n_obs, groups, fit, R2
)

saveRDS(
  meta_input,
  file = file.path(models_dir, "meta_input_metafor.RDS")
)

############################################################
# End of Script
############################################################
