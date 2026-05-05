############################################################
# Meta-analysis for position + gender model (m_pos_gender)
# Outcomes: GLOBAL_C, LOCAL_C, GENDERMale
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
# 2. Specify model and terms for this RQ (position + gender)
############################################################

rq_model <- "m_pos_gender"
rq_terms <- c("GLOBAL_C", "LOCAL_C", "GENDERMale")  # position predictors + gender
K <- length(rq_terms)

############################################################
# 3. Subset estimates and vcov to this model/terms
############################################################

# Estimates for GLOBAL_C, LOCAL_C, GENDERMale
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
# 4. Keep only countries that have ALL requested terms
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
    warning("Country ", cc, " is missing some vcov entries for m_pos_gender: ",
            paste0("(", missing_pairs$term_row, ",", missing_pairs$term_col, ")", collapse = "; "))
  }
  
  M <- matrix(NA_real_, nrow = K, ncol = K,
              dimnames = list(rq_terms, rq_terms))
  
  if (nrow(mat) == 0) {
    # no information at all: return all-NA matrix
    return(M)
  }
  
  for (i in seq_len(nrow(mat))) {
    r <- as.character(mat$term_row[i])
    c <- as.character(mat$term_col[i])
    if (!is.na(r) && !is.na(c) &&
        r %in% rq_terms && c %in% rq_terms) {
      M[r, c] <- mat$cov[i]
    }
  }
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
  message("Dropping countries with incomplete vcov for m_pos_gender: ",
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

yi          <- est_sub$estimate          # stacked: GLOBAL_C, LOCAL_C, GENDERMale per country
outcome     <- est_sub$term              # factor with levels GLOBAL_C, LOCAL_C, GENDERMale
country_vec <- est_sub$country

V <- bdiag(Sigma_list) |> as.matrix()

############################################################
# 8. Multivariate random-effects meta-analysis (GLOBAL, LOCAL, GENDERMale)
############################################################

MV_pos_gender <- rma.mv(
  yi     = yi,
  V      = V,
  mods   = ~ outcome - 1,            # separate pooled means per outcome
  random = ~ outcome | country_vec,  # correlated random effects per country
  struct = "UN",                     # unstructured covariance for random effects
  method = "ML"
)

summary(MV_pos_gender)

# Pooled estimates (log-odds) and odds ratios
pooled_pos_gender <- data.frame(
  outcome = levels(outcome),
  est     = MV_pos_gender$beta,
  se      = MV_pos_gender$se
) %>%
  mutate(
    ci_lo = est - 1.96 * se,
    ci_hi = est + 1.96 * se,
    OR    = exp(est),
    OR_lo = exp(ci_lo),
    OR_hi = exp(ci_hi)
  )

pooled_pos_gender

predict(MV_pos_gender, transf = exp, digits = 2)


############################################################
# Forest plots for m_pos_gender
# (GLOBAL_C, LOCAL_C, GENDERMale)
############################################################

############################################################
# Helper 1: build univariate rma object for a single term
#           in m_pos_gender, using per-country estimates
############################################################

build_uni_for_term_pos_gender <- function(term_name) {
  # 1) country-specific estimates for this term
  est_sub_term <- estimates %>%
    filter(model == "m_pos_gender",
           term  == term_name) %>%
    mutate(country = as.character(country))
  
  # 2) corresponding variances (diagonal elements of vcov for this term)
  vcov_sub_term <- vcov_long %>%
    filter(model    == "m_pos_gender",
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
# Helper 2: make forest plot for one term in m_pos_gender
############################################################

make_forest_m_pos_gender <- function(term_name,
                                     mv_fit    = MV_pos_gender,
                                     pooled_df = pooled_pos_gender,
                                     file,
                                     OR_scale  = TRUE) {
  res_uni <- build_uni_for_term_pos_gender(term_name)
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
           transf  = exp,          # log-odds -> OR
           refline = 1,
           xlab    = paste0("Odds ratio (", term_name, ")"),
           order   = "obs",
           cex     = 0.8)
  } else {
    forest(b_uni,
           slab    = slabs_full,
           refline = 0,
           xlab    = paste0("Log-odds (", term_name, ")"),
           order   = "obs",
           cex     = 0.8)
  }
  
  dev.off()
}


############################################################
# Create forest plots for GLOBAL_C, LOCAL_C, GENDERMale
############################################################

# Adjust paths / filenames as you like
make_forest_m_pos_gender(
  term_name = "GLOBAL_C",
  file      = file.path(models_dir, "results_fig_m_pos_gender_GLOBAL_C_OR.pdf"),
  OR_scale  = TRUE
)

make_forest_m_pos_gender(
  term_name = "LOCAL_C",
  file      = file.path(models_dir, "results_fig_m_pos_gender_LOCAL_C_OR.pdf"),
  OR_scale  = TRUE
)

make_forest_m_pos_gender(
  term_name = "GENDERMale",
  file      = file.path(models_dir, "results_fig_m_pos_gender_GENDERMale_OR.pdf"),
  OR_scale  = TRUE
)

make_forest_m_pos_gender <- function(term_name,
                                     mv_fit      = MV_pos_gender,
                                     pooled_df   = pooled_pos_gender,
                                     file,
                                     OR_scale    = TRUE,
                                     model_info  = model_info) {
  res_uni <- build_uni_for_term_pos_gender(term_name)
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
  
  # Country labels
  slabs_full <- country_lookup$country_name[
    match(res_uni$dat_term$country, country_lookup$country)
  ]
  
  # Attach n_scale and n_stundetid from model_info
  dat_term_ext <- res_uni$dat_term %>%
    left_join(
      model_info %>%
        mutate(country = as.character(country)),
      by = c("country", "model")
    )
  
  # Check the columns exist; adjust if your names differ
  # e.g. if it's "n_studentid" and "n_scale_pos_gender", change here.
  stopifnot("n_scale"     %in% names(dat_term_ext))
  stopifnot("n_studentid" %in% names(dat_term_ext))
  
  pdf(file, width = 8, height = 10)
  
  # Move Scales a bit more to the right (closer to the axis than Students)
  ilab_x_students <- -2.1   # Students (left)
  ilab_x_scale    <- -1.0   # Scales (to the right of Students)
  
  if (OR_scale) {
    forest(b_uni,
           slab      = slabs_full,
           transf    = exp,
           refline   = 1,
           xlab      = paste0("Odds ratio (", term_name, ")"),
           order     = "obs",
           cex       = 0.8,
           header    = "Country",
           ilab      = cbind(dat_term_ext$n_scale,
                             dat_term_ext$n_studentid),
           ilab.xpos = c(ilab_x_scale, ilab_x_students))
  } else {
    forest(b_uni,
           slab      = slabs_full,
           refline   = 0,
           xlab      = paste0("Log-odds (", term_name, ")"),
           order     = "obs",
           cex       = 0.8,
           header    = "Country",
           ilab      = cbind(dat_term_ext$n_scale,
                             dat_term_ext$n_studentid),
           ilab.xpos = c(ilab_x_scale, ilab_x_students))
  }
  
  # Column headers for ilab columns: Students, Scales
  op  <- par(xpd = TRUE)
  usr <- par("usr")
  
  # Put them slightly below the top of the plotting region,
  # which matches the Country header row reasonably well.
  y_header <- usr[4] - 0.02 * (usr[4] - usr[3])
  
  text(x = ilab_x_students,
       y = y_header,
       labels = "Students",
       cex = 0.8,
       font = 2)   # bold, to match Country
  
  text(x = ilab_x_scale,
       y = y_header,
       labels = "Scales",
       cex = 0.8,
       font = 2)   # bold, to match Country
  
  par(op)
  dev.off()
}

make_forest_m_pos_gender(
  term_name  = "GENDERMale",
  file       = file.path(models_dir, "results_fig_m_pos_gender_GENDERMale_OR.pdf"),
  OR_scale   = TRUE,
  model_info = model_info
)
