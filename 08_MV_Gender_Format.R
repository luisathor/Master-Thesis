############################################################
# Multivariate MA for m_gender_format_construct
# Outcomes:
#   GLOBAL_C, LOCAL_C, GENDERMale,
#   CONSTRUCT2, CONSTRUCT3, CONSTRUCT4,
#   FORMAT2, FORMAT3, FORMAT4,
#   GENDERMale:FORMAT2, GENDERMale:FORMAT3, GENDERMale:FORMAT4
#
# Data source: meta_input_metafor_new.RDS
############################################################

library(dplyr)
library(tidyr)
library(metafor)
library(Matrix)

############################################################
# 1. Load meta_input
############################################################

models_dir <- "/Users/luisa/Documents/Master Thesis/data/country_models/"

meta_input <- readRDS(file.path(models_dir, "meta_input_metafor.RDS"))

estimates  <- meta_input$estimates   # per country, model, term
vcov_long  <- meta_input$vcov        # per country, model, term_row, term_col, cov
model_info <- meta_input$model_info  # per country, model (n, groups, R2, etc.)

############################################################
# 2. Exclude benchmarking units
############################################################

exclude_countries <- c("aad", "adu", "ash")

estimates  <- estimates  %>%
  filter(!as.character(country) %in% exclude_countries)

vcov_long  <- vcov_long  %>%
  filter(!as.character(country) %in% exclude_countries)

model_info <- model_info %>%
  filter(!as.character(country) %in% exclude_countries)

# Country name lookup
country_lookup <- model_info %>%
  distinct(
    country = as.character(country),
    country_name
  )

############################################################
# 3. Specify model and requested terms
############################################################

rq_model <- "m_gender_format_construct"

rq_terms <- c(
  "GLOBAL_C", "LOCAL_C", "GENDERMale",
  "CONSTRUCT2", "CONSTRUCT3", "CONSTRUCT4",
  "FORMAT2", "FORMAT3", "FORMAT4",
  "GENDERMale:FORMAT2", "GENDERMale:FORMAT3", "GENDERMale:FORMAT4"
)

# Optional: check what terms actually exist in this model
cat("Terms available in", rq_model, ":\n")
print(sort(unique(estimates$term[estimates$model == rq_model])))

# If some requested terms are completely absent, they will be dropped later.
K <- length(rq_terms)

############################################################
# 4. Subset estimates and vcov to this model/terms
############################################################

est_sub <- estimates %>%
  filter(model == rq_model,
         term %in% rq_terms) %>%
  mutate(
    term    = factor(term, levels = rq_terms),
    country = as.character(country)
  ) %>%
  arrange(country, term)

if (nrow(est_sub) == 0) {
  stop("No rows found for model ", rq_model,
       " and the specified rq_terms. Check term names.")
}

countries <- unique(est_sub$country)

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
# 5. Keep only countries that have ALL selected terms
############################################################

good_countries <- est_sub %>%
  group_by(country) %>%
  summarize(n_terms = n_distinct(term), .groups = "drop") %>%
  filter(n_terms == K) %>%
  pull(country)

if (length(good_countries) == 0) {
  stop("No country has all ", K, " requested terms for model ", rq_model,
       ". Consider relaxing rq_terms or K.")
}

countries <- intersect(countries, good_countries)

est_sub <- est_sub %>%
  filter(country %in% countries) %>%
  arrange(country, term)

countries <- unique(est_sub$country)

############################################################
# 6. Safe function to build per-country covariance matrices
############################################################

get_cov_matrix_country <- function(cc) {
  mat <- vcov_sub %>%
    filter(country == cc) %>%
    filter(term_row %in% rq_terms,
           term_col %in% rq_terms,
           !is.na(term_row),
           !is.na(term_col)) %>%
    select(term_row, term_col, cov)
  
  needed_pairs <- expand.grid(term_row = rq_terms,
                              term_col = rq_terms,
                              stringsAsFactors = FALSE)
  missing_pairs <- anti_join(needed_pairs, mat, by = c("term_row", "term_col"))
  
  if (nrow(missing_pairs) > 0) {
    warning("Country ", cc, " is missing some vcov entries for ",
            rq_model, ": ",
            paste0("(", missing_pairs$term_row, ",", missing_pairs$term_col, ")", collapse = "; "))
  }
  
  M <- matrix(NA_real_, nrow = K, ncol = K,
              dimnames = list(rq_terms, rq_terms))
  
  if (nrow(mat) == 0) return(M)
  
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
# 7. Build per-country covariance matrices and drop bad ones
############################################################

Sigma_list_raw <- lapply(countries, get_cov_matrix_country)

good_idx <- vapply(
  Sigma_list_raw,
  function(M) !any(is.na(M)),
  FUN.VALUE = logical(1)
)

countries_good <- countries[good_idx]
Sigma_list     <- Sigma_list_raw[good_idx]

if (length(countries_good) == 0) {
  stop("All countries have incomplete vcov for ", rq_model,
       " given rq_terms. No country remains after NA filtering.")
}

if (any(!good_idx)) {
  message("Dropping countries with incomplete vcov for ", rq_model, ": ",
          paste(countries[!good_idx], collapse = ", "))
}

est_sub <- est_sub %>%
  filter(country %in% countries_good) %>%
  arrange(country, term)

countries <- unique(est_sub$country)

############################################################
# 8. Build yi and block-diagonal V
############################################################

yi          <- est_sub$estimate
outcome     <- est_sub$term
country_vec <- est_sub$country

cat("Number of observations in yi:", length(yi), "\n")
cat("Number of countries:", length(unique(country_vec)), "\n")
cat("Outcome frequency:\n")
print(table(outcome))

V <- bdiag(Sigma_list) |> as.matrix()

############################################################
# 9. Multivariate random-effects meta-analysis
############################################################

MV_gender_format_construct <- rma.mv(
  yi     = yi,
  V      = V,
  mods   = ~ outcome - 1,
  random = ~ outcome | country_vec,
  struct = "DIAG",
  method = "REML"
)

summary(MV_gender_format_construct)

############################################################
# 10. Pooled effects (log-odds and OR)
############################################################

pooled_gender_format_construct <- data.frame(
  outcome = levels(outcome),
  est     = MV_gender_format_construct$beta,
  se      = MV_gender_format_construct$se
) %>%
  mutate(
    ci_lo = est - 1.96 * se,
    ci_hi = est + 1.96 * se,
    OR    = exp(est),
    OR_lo = exp(ci_lo),
    OR_hi = exp(ci_hi)
  )

pooled_gender_format_construct

############################################################
# 11. Dimensionality check for the 12×12 fixed-effect covariance
############################################################

fit <- MV_gender_format_construct

param_names <- c("outcomeGLOBAL_C",
                 "outcomeLOCAL_C",
                 "outcomeGENDERMale",
                 "outcomeCONSTRUCT2",
                 "outcomeCONSTRUCT3",
                 "outcomeCONSTRUCT4",
                 "outcomeFORMAT2",
                 "outcomeFORMAT3",
                 "outcomeFORMAT4",
                 "outcomeGENDERMale:FORMAT2",
                 "outcomeGENDERMale:FORMAT3",
                 "outcomeGENDERMale:FORMAT4")

# Only keep those that actually exist in the fit
param_names <- param_names[param_names %in% rownames(vcov(fit))]

Vc   <- vcov(fit)
Vc_sub <- Vc[param_names, param_names, drop = FALSE]

eig_Vc <- eigen(Vc_sub)
eig_vals <- eig_Vc$values
eig_vals

plot(eig_vals,
     type = "b", pch = 19,
     xlab = "Component",
     ylab = "Eigenvalue",
     main = paste0("Scree plot of ", length(param_names),
                   "×", length(param_names), " fixed-effect covariance"))
abline(h = 0, col = "red", lty = 2)

Rc     <- cov2cor(Vc_sub)
eig_Rc <- eigen(Rc)$values
eig_Rc

############################################################
# 12. Forest-plot helpers (univariate + overlay MV pooled)
############################################################

build_uni_for_term_gender_format <- function(term_name) {
  est_sub_term <- estimates %>%
    filter(model == rq_model,
           term  == term_name) %>%
    mutate(country = as.character(country))
  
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

make_forest_gender_format <- function(term_name,
                                      mv_fit,
                                      pooled_df,
                                      file,
                                      OR_scale = TRUE) {
  res_uni <- build_uni_for_term_gender_format(term_name)
  b_uni   <- res_uni$rma_uni
  
  idx_mv <- which(pooled_df$outcome == term_name)
  if (length(idx_mv) != 1) {
    warning("Term ", term_name, " not found or duplicated in pooled_df$outcome. Skipping.")
    return(invisible(NULL))
  }
  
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
           transf  = exp,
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
# 13. Create forest plots for all terms
############################################################

terms_gender_format_construct <- rq_terms  # reuse the same list

for (tn in terms_gender_format_construct) {
  file_name <- paste0("results_fig_m_gender_format_construct_",
                      gsub(":", "_", tn), "_OR.pdf")
  make_forest_gender_format(
    term_name = tn,
    mv_fit    = MV_gender_format_construct,
    pooled_df = pooled_gender_format_construct,
    file      = file.path(models_dir, file_name),
    OR_scale  = TRUE
  )
}
