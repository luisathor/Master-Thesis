############################################################
# Meta-analysis for full construct model (m_full_construct)
# Outcomes:
#   GLOBAL_C, LOCAL_C, GENDERMale,
#   FORMAT2, FORMAT3, FORMAT4,
#   CONSTRUCT2, CONSTRUCT3, CONSTRUCT4
# Data source: meta_input_metafor.RDS
############################################################

library(dplyr)
library(tidyr)
library(metafor)
library(Matrix)

############################################################
# 1. Load meta_input
############################################################

models_dir <- "/Users/luisa/Documents/Master Thesis/data/country_models"

meta_input <- readRDS(file.path(models_dir, "meta_input_metafor.RDS"))

estimates  <- meta_input$estimates   # per country, model, term
vcov_long  <- meta_input$vcov        # per country, model, term_row, term_col, cov
model_info <- meta_input$model_info  # per country, model (n, groups, R2, etc.)

############################################################
# Exclude the benchmarking units (first three rows)
############################################################

exclude_countries <- c("aad", "adu", "ash")

# Filter them out from all relevant objects
estimates  <- estimates  %>%
  filter(!as.character(country) %in% exclude_countries)

vcov_long  <- vcov_long  %>%
  filter(!as.character(country) %in% exclude_countries)

model_info <- model_info %>%
  filter(!as.character(country) %in% exclude_countries)

# Rebuild country_lookup after exclusion
country_lookup <- model_info %>%
  distinct(
    country = as.character(country),
    country_name
  )

############################################################
# 2. Specify model and terms for this RQ (full construct)
############################################################

rq_model <- "m_full_construct"
rq_terms <- c(
  "GLOBAL_C", "LOCAL_C", "GENDERMale",
  "FORMAT2", "FORMAT3", "FORMAT4",
  "CONSTRUCT2", "CONSTRUCT3", "CONSTRUCT4"
)
K <- length(rq_terms)

############################################################
# 3. Subset estimates and vcov to this model/terms
############################################################

# Estimates for selected terms
est_sub <- estimates %>%
  filter(model == rq_model,
         term %in% rq_terms) %>%
  mutate(
    term    = factor(term, levels = rq_terms),
    country = as.character(country)
  ) %>%
  arrange(country, term)

# Countries seen in estimates
countries <- unique(est_sub$country)

# Vcov entries for these terms in this model
vcov_sub <- vcov_long %>%
  filter(model == rq_model,
         term_row %in% rq_terms,
         term_col %in% rq_terms) %>%
  mutate(
    term_row = as.character(term_row),
    term_col = as.character(term_col),
    country  = as.character(country)
  )

############################################################
# 4. Keep only countries that have ALL selected terms
############################################################

good_countries <- est_sub %>%
  group_by(country) %>%
  summarize(n_terms = n_distinct(term), .groups = "drop") %>%
  filter(n_terms == K) %>%
  pull(country)

countries <- intersect(countries, good_countries)

# Restrict estimates to these countries
est_sub <- est_sub %>%
  filter(country %in% countries) %>%
  arrange(country, term)

# Recompute countries in the final order
countries <- unique(est_sub$country)

############################################################
# 5. Safe function to build per-country covariance matrices
############################################################

get_cov_matrix_country <- function(cc) {
  mat <- vcov_sub %>%
    filter(country == cc) %>%
    # keep only rows that fully match our terms
    filter(term_row %in% rq_terms,
           term_col %in% rq_terms,
           !is.na(term_row),
           !is.na(term_col)) %>%
    select(term_row, term_col, cov)
  
  # Check if we have all needed combinations
  needed_pairs <- expand.grid(term_row = rq_terms,
                              term_col = rq_terms,
                              stringsAsFactors = FALSE)
  missing_pairs <- anti_join(needed_pairs, mat, by = c("term_row", "term_col"))
  
  if (nrow(missing_pairs) > 0) {
    warning("Country ", cc, " is missing some vcov entries for m_full_construct: ",
            paste0("(", missing_pairs$term_row, ",", missing_pairs$term_col, ")", collapse = "; "))
  }
  
  M <- matrix(NA_real_, nrow = K, ncol = K,
              dimnames = list(rq_terms, rq_terms))
  
  if (nrow(mat) == 0) {
    # no information at all: return all-NA matrix
    return(M)
  }
  
  for (i in seq_len(nrow(mat))) {
    # coerce to character explicitly to avoid factor indexing issues
    r <- as.character(mat$term_row[i])
    c <- as.character(mat$term_col[i])
    if (!is.na(r) && !is.na(c) &&
        r %in% rq_terms && c %in% rq_terms) {
      M[r, c] <- mat$cov[i]
    }
  }
  # enforce symmetry
  M[lower.tri(M)] <- t(M)[lower.tri(M)]
  M
}

############################################################
# 6. Build per-country covariance matrices and drop bad ones
############################################################

Sigma_list_raw <- lapply(countries, get_cov_matrix_country)

# Identify countries with NA in their covariance matrices
good_idx <- sapply(Sigma_list_raw, function(M) !any(is.na(M)))
countries_good <- countries[good_idx]
Sigma_list     <- Sigma_list_raw[good_idx]

if (any(!good_idx)) {
  message("Dropping countries with incomplete vcov for m_full_construct: ",
          paste(countries[!good_idx], collapse = ", "))
}

# Restrict estimates again to these countries
est_sub <- est_sub %>%
  filter(country %in% countries_good) %>%
  arrange(country, term)

countries <- unique(est_sub$country)

############################################################
# 7. Build yi and block-diagonal V
############################################################

yi          <- est_sub$estimate          # stacked coefficients per country
outcome     <- est_sub$term              # factor with all rq_terms as levels
country_vec <- est_sub$country

V <- bdiag(Sigma_list) |> as.matrix()


############################################################
# 8. Multivariate random-effects meta-analysis
############################################################


MV_full_construct <- rma.mv(
  yi     = yi,
  V      = V,
  mods   = ~ outcome - 1,
  random = ~ outcome | country_vec,
  struct = "UN",                     # unstructured covariance for random effects
  method = "ML"
  # control = list(maxiter = 10000, optimizer = "bobyqa") # use if needed
)

summary(MV_full_construct)

pooled_full_construct <- data.frame(
  outcome = levels(outcome),
  est     = MV_full_construct$beta,
  se      = MV_full_construct$se
) %>%
  mutate(
    ci_lo = est - 1.96 * se,
    ci_hi = est + 1.96 * se,
    OR    = exp(est),
    OR_lo = exp(ci_lo),
    OR_hi = exp(ci_hi)
  )

pooled_full_construct

############################################################
# Forest plots for m_full_construct
############################################################

############################################################
# Helper 1: build univariate rma object for a single term
#           in m_full_construct
############################################################

build_uni_for_term_full_construct <- function(term_name) {
  # 1) country-specific estimates for this term
  est_sub_term <- estimates %>%
    filter(model == "m_full_construct",
           term  == term_name) %>%
    mutate(country = as.character(country))
  
  # 2) corresponding variances (diagonal elements of vcov for this term)
  vcov_sub_term <- vcov_long %>%
    filter(model    == "m_full_construct",
           term_row == term_name,
           term_col == term_name) %>%
    mutate(country = as.character(country))
  
  dat_term <- est_sub_term %>%
    left_join(vcov_sub_term, by = c("country", "model"),
              suffix = c("", "_vcov")) %>%
    rename(yi = estimate, vi = cov) %>%
    filter(!is.na(yi), !is.na(vi))
  
  # 3) univariate random-effects meta-analysis (log-odds scale)
  rma_uni <- rma(yi = yi, vi = vi, data = dat_term, method = "REML")
  
  list(
    rma_uni  = rma_uni,
    dat_term = dat_term
  )
}

############################################################
# Helper 2: make forest plot for one term in m_full_construct
############################################################

make_forest_full_construct <- function(term_name,
                                       mv_fit    = MV_full_construct,
                                       pooled_df = pooled_full_construct,
                                       file,
                                       OR_scale  = TRUE) {
  res_uni <- build_uni_for_term_full_construct(term_name)
  b_uni   <- res_uni$rma_uni
  
  # index of term in multivariate pooled table
  idx_mv <- which(pooled_df$outcome == term_name)
  
  # overwrite pooled stats with multivariate results
  b_uni$b     <- mv_fit$beta[idx_mv]
  b_uni$beta  <- mv_fit$beta[idx_mv]
  b_uni$se    <- mv_fit$se[idx_mv]
  b_uni$zval  <- mv_fit$zval[idx_mv]
  b_uni$pval  <- mv_fit$pval[idx_mv]
  b_uni$ci.lb <- mv_fit$ci.lb[idx_mv]
  b_uni$ci.ub <- mv_fit$ci.ub[idx_mv]
  
 
  
  slabs_full <- country_lookup$country_name[
    match(res_uni$dat_term$country, country_lookup$country)
  ]

  pdf(file, width = 8, height = 10)
  
  if (OR_scale) {
    forest(b_uni,
           slab    = slabs_full,
           transf  = exp,             # log-odds -> OR
           refline = 1,
           xlab    = paste0("Odds ratio (", term_name, ")"),
           order   = "obs",
           cex     = 0.8)
  } else {
    forest(b_uni,
           slab    =  slabs_full,
           refline = 0,
           xlab    = paste0("Log-odds (", term_name, ")"),
           order   = "obs",
           cex     = 0.8)
  }
  
  dev.off()
}

############################################################
#  Create forest plots for all terms in m_full_construct
############################################################

terms_full_construct <- c(
  "GLOBAL_C", "LOCAL_C", "GENDERMale",
  "FORMAT2", "FORMAT3", "FORMAT4",
  "CONSTRUCT2", "CONSTRUCT3", "CONSTRUCT4"
)

# Loop over all terms and save one PDF per coefficient
for (tn in terms_full_construct) {
  file_name <- paste0("results_fig_m_full_construct_", tn, "_OR.pdf")
  make_forest_full_construct(
    term_name = tn,
    file      = file.path(models_dir, file_name),
    OR_scale  = TRUE
  )
}

# 1. Define mapping for the 4 response formats
format_map <- tibble::tibble(
  outcome = c("GENDERMale", "FORMAT2",     "FORMAT3",          "FORMAT4"),
  label   = c(
    "Dichotomous",          # GENDERMale: overall gender effect
    "Multiple Choice",      # FORMAT2
    "Likert Agreement",     # FORMAT3
    "Likert Frequency"      # FORMAT4
  )
)

# 2. Extract the 4 format rows from the pooled meta-analysis results
df_formats <- pooled_full_construct %>%
  semi_join(format_map, by = "outcome") %>%
  left_join(format_map,   by = "outcome") %>%
  # enforce desired top-to-bottom order
  mutate(
    label = factor(
      label,
      levels = c("Dichotomous",
                 "Multiple Choice",
                 "Likert Agreement",
                 "Likert Frequency")
    )
  ) %>%
  arrange(label)  # ensures rows are in that order

# 3. Build a simple "rma.uni" object to feed into forest()
rma_formats <- rma(
  yi  = df_formats$est,
  sei = df_formats$se,
  method = "FE"   # method doesn't matter much; no summary will be drawn
)

# 4. Forest plot with response formats in the desired order
pdf(file.path(models_dir, "Figure_formats_gender_OR_metafor.pdf"),
    width = 6, height = 4)

forest(rma_formats,
       slab    = as.character(df_formats$label),
       transf  = exp,          # log-odds -> OR
       refline = 1,            # OR = 1 => no gender difference
       addfit  = FALSE,        # no overall diamond
       xlab    = "Odds ratio (male vs. female)",
       header  = "Format",  
       cex     = 0.9)

dev.off()

############################################################
# Forest plot: 4 constructs (Construct 1–4) on the y-axis
# Using pooled_full_construct from MV_full_construct
############################################################

library(dplyr)
library(tibble)
library(metafor)

# 1. Define mapping for the 4 constructs
construct_map <- tibble(
  outcome = c("GENDERMale", "CONSTRUCT2",   "CONSTRUCT3",    "CONSTRUCT4"),
  label   = c(
    "Home Context",   # overall gender effect, baseline construct
    "School Context",               # CONSTRUCT2
    "Classroom Context",               # CONSTRUCT3
    "Student Attributes"                # CONSTRUCT4
  )
)

# 2. Extract the 4 construct rows from the pooled meta-analysis results
df_constructs <- pooled_full_construct %>%
  semi_join(construct_map, by = "outcome") %>%
  left_join(construct_map,   by = "outcome") %>%
  # enforce desired top-to-bottom order
  mutate(
    label = factor(
      label,
      levels = c(
        "Home Context",   # overall gender effect, baseline construct
        "School Context",               # CONSTRUCT2
        "Classroom Context",               # CONSTRUCT3
        "Student Attributes"                # CONSTRUCT4
      )
    )
  ) %>%
  arrange(label)

# 3. Build a simple "rma.uni" object to feed into forest()
rma_constructs <- rma(
  yi  = df_constructs$est,
  sei = df_constructs$se,
  method = "FE"   # method is irrelevant here; no summary will be drawn
)

# 4. Forest plot with custom header "Construct"
pdf(file.path(models_dir, "Figure_constructs_gender_OR_metafor.pdf"),
    width = 6, height = 4)

forest(rma_constructs,
       slab    = as.character(df_constructs$label),
       transf  = exp,          # log-odds -> OR
       refline = 1,            # OR = 1 => no gender difference
       addfit  = FALSE,        # no overall diamond
       xlab    = "Odds ratio (male vs. female)",
       header  = "Construct",  # left column title
       cex     = 0.9)

dev.off()


