############################################################
# Meta-analysis for position model (m_pos) using metafor
# Outcomes: GLOBAL_C and LOCAL_C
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

country_lookup <- model_info %>%
  distinct(country = as.character(country),
           country_name)

############################################################
# Exclude the benchmarking units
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
# 2. Specify model and terms for this RQ (position effects)
############################################################

rq_model <- "m_pos"
rq_terms <- c("GLOBAL_C", "LOCAL_C")  # position predictors
K <- length(rq_terms)

############################################################
# 3. Subset estimates and vcov to this model/terms
############################################################

# Estimates for GLOBAL_C and LOCAL_C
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
# 4. Keep only countries that have BOTH position terms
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
    # keep only rows that fully match terms
    filter(term_row %in% rq_terms,
           term_col %in% rq_terms,
           !is.na(term_row),
           !is.na(term_col)) %>%
    select(term_row, term_col, cov)
  
  # Check all needed combinations
  needed_pairs <- expand.grid(term_row = rq_terms,
                              term_col = rq_terms,
                              stringsAsFactors = FALSE)
  missing_pairs <- anti_join(needed_pairs, mat, by = c("term_row", "term_col"))
  
  if (nrow(missing_pairs) > 0) {
    warning("Country ", cc, " is missing some vcov entries for m_pos: ",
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
# 6. Build per-country covariance matrices
############################################################

Sigma_list <- lapply(countries, get_cov_matrix_country)

# sanity check
if (any(sapply(Sigma_list, function(M) any(is.na(M))))) {
  stop("Some countries have NA entries in their covariance matrices.")
}

############################################################
# 7. Build yi and block-diagonal V
############################################################

yi          <- est_sub$estimate          # stacked: GLOBAL_C, LOCAL_C per country
outcome     <- est_sub$term              # factor with levels GLOBAL_C, LOCAL_C
country_vec <- est_sub$country

V <- bdiag(Sigma_list) |> as.matrix()

#CHECK
cc <- countries[1]
Sigma_list[[1]]
est_sub %>% filter(country == cc)

############################################################
# 8. Multivariate random-effects meta-analysis (GLOBAL & LOCAL)
############################################################

MV_pos <- rma.mv(
  yi     = yi,
  V      = V,
  mods   = ~ outcome - 1,            # separate pooled means per outcome
  random = ~ outcome | country_vec,  # correlated random effects per country
  struct = "UN",                     # unstructured covariance for random effects
  method = "ML"
)

summary(MV_pos)

# Pooled estimates (log-odds) and odds ratios
pooled <- data.frame(
  outcome = levels(outcome),
  est     = MV_pos$beta,
  se      = MV_pos$se
) %>%
  mutate(
    ci_lo = est - 1.96 * se,
    ci_hi = est + 1.96 * se,
    OR    = exp(est),
    OR_lo = exp(ci_lo),
    OR_hi = exp(ci_hi)
  )

pooled

############################################################
# PLOTTING
############################################################
############################################################
# 3. Helper: build univariate rma object for a single term
#    (for forest plotting), then overwrite pooled estimate
#    with the multivariate result
############################################################

build_uni_for_term <- function(rq_model, term_name) {
  # country-specific estimates
  est_sub_term <- estimates %>%
    filter(model == rq_model,
           term  == term_name) %>%
    mutate(country = as.character(country))
  
  # corresponding variances (diagonal of vcov for that term)
  vcov_sub_term <- vcov_long %>%
    filter(model    == rq_model,
           term_row == term_name,
           term_col == term_name) %>%
    mutate(country = as.character(country))
  
  dat_term <- est_sub_term %>%
    left_join(vcov_sub_term, by = c("country", "model"),
              suffix = c("", "_vcov")) %>%
    rename(yi = estimate, vi = cov) %>%
    filter(!is.na(yi), !is.na(vi))
  
  rma_uni <- rma(yi = yi, vi = vi, data = dat_term, method = "REML")
  
  list(
    rma_uni  = rma_uni,
    dat_term = dat_term
  )
}

############################################################
# 4. Helper: make forest plot for one term in m_pos
#    with full country names as labels, no summary diamond
############################################################

make_forest_m_pos <- function(term_name,
                              mv_fit    = MV_pos,
                              pooled_df = pooled,
                              file,
                              OR_scale  = TRUE) {
  res_uni <- build_uni_for_term("m_pos", term_name)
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
  
  ## ----- country labels (full names) -----
  country_codes <- res_uni$dat_term$country
  
  slabs_full <- country_lookup$country_name[
    match(country_codes, country_lookup$country)
  ]
  
  pdf(file, width = 8, height = 10)
  
  if (OR_scale) {
    forest(b_uni,
           slab    = slabs_full,
           transf  = exp,
           refline = 1,
           xlab    = paste0("Odds ratio (", term_name, ")"),
           order   = "obs",
           cex     = 0.8,
           addfit  = FALSE)   # <-- no summary diamond
  } else {
    forest(b_uni,
           slab    = slabs_full,
           refline = 0,
           xlab    = paste0("Log-odds (", term_name, ")"),
           order   = "obs",
           cex     = 0.8,
           addfit  = FALSE)   # <-- no summary diamond
  }
  
  dev.off()
}

############################################################
# 5. Create forest plots for GLOBAL_C and LOCAL_C
############################################################

make_forest_m_pos(term_name = "GLOBAL_C",
                  file      = file.path(models_dir, "results_fig_m_pos_GLOBAL_C_OR.pdf"),
                  OR_scale  = TRUE)

make_forest_m_pos(term_name = "LOCAL_C",
                  file      = file.path(models_dir, "results_fig_m_pos_LOCAL_C_OR.pdf"),
                  OR_scale  = TRUE)


############################################################
# End of script
############################################################
