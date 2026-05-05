############################################
# Model Loop for all countries
############################################

library(lme4)
library(dplyr)

############################################
# Control settings
############################################

ctrl <- glmerControl(
  optimizer = "bobyqa",
  optCtrl = list(maxfun = 1e5)
)

############################################
# Function: fit all models for one country
############################################

fit_models_one_country <- function(dat) {
  dat <- dat %>%
    mutate(
      GENDER    = factor(GENDER),
      FORMAT    = factor(FORMAT),
      CONSTRUCT = factor(CONSTRUCT),
      SCALE     = factor(SCALE),
      STUDENTID = factor(STUDENTID)
    )
  
  # NULL MODEL
  m_null <- glmer(
    NONRESPONSE ~ 1 +
      (1 | STUDENTID) +
      (1 | SCALE),
    family  = binomial,
    data    = dat,
    control = ctrl
  )
  
  # ITEM POSITION
  m_pos <- glmer(
    NONRESPONSE ~ GLOBAL_C + LOCAL_C +
      (1 | STUDENTID) +
      (1 | SCALE),
    family  = binomial,
    data    = dat,
    control = ctrl
  )
  
  # MODEL 2: Gender (above and beyond position)
  m_pos_gender <- glmer(
    NONRESPONSE ~ GLOBAL_C + LOCAL_C + GENDER +
      (1 | STUDENTID) +
      (1 | SCALE),
    family  = binomial,
    data    = dat,
    control = ctrl
  )
  
  # MODEL 3A: + Format and Construct
  m_full_construct <- glmer(
    NONRESPONSE ~ GLOBAL_C + LOCAL_C + GENDER +
      FORMAT + CONSTRUCT +
      (1 | STUDENTID) +
      (1 | SCALE),
    family  = binomial,
    data    = dat,
    control = ctrl
  )
  
  # MODEL 4A: Gender × Format interaction
  m_gender_format_c <- glmer(
    NONRESPONSE ~ GLOBAL_C + LOCAL_C + CONSTRUCT+
      GENDER * FORMAT +
      (1 | STUDENTID) +
      (1 | SCALE),
    family  = binomial,
    data    = dat,
    control = ctrl
  )
  
  list(
    m_null           = m_null,
    m_pos            = m_pos,
    m_pos_gender     = m_pos_gender,
    m_full_construct = m_full_construct,
    m_gender_format_c  = m_gender_format_c
  )
}

############################################
# Paths
############################################

data_dir   <- "/Users/luisa/Documents/Master Thesis/data/data sets"
models_dir <- "/Users/luisa/Documents/Master Thesis/data/country_models"

if (!dir.exists(models_dir)) dir.create(models_dir)

############################################
# List all country .rds files
############################################

rds_files <- list.files(
  path       = data_dir,
  pattern    = "^[a-z]{3}\\.rds$",  # e.g. "aut.rds", "arm.rds"
  full.names = TRUE
)

############################################
# Loop over files, fit and save models
############################################

errors_by_country <- list()

for (f in rds_files) {
  country_code <- tools::file_path_sans_ext(basename(f))  # "aut" from "aut.rds"
  message("Fitting models for country: ", country_code)
  
  dat <- readRDS(f)
  
  res <- tryCatch(
    {
      fit_models_one_country(dat)
    },
    error = function(e) {
      message("  ERROR in country ", country_code, ": ", conditionMessage(e))
      errors_by_country[[country_code]] <<- e
      NULL
    }
  )
  
  if (!is.null(res)) {
    saveRDS(
      res,
      file = file.path(models_dir, paste0("models_", country_code, ".RDS"))
    )
  }
  
  gc()
}

# Save the error log (if any)
saveRDS(
  errors_by_country,
  file = file.path(models_dir, "errors_by_country.RDS")
)

