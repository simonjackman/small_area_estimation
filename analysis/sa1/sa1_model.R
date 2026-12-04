# sa1_model.R
#
# Fit the SA1-level vote share model with demographic covariates.
#
# Model:
#   V_counts[j] ~ Multinomial(theta_j, n_j)
#   theta_j     = sum_k A[j,k] * theta_k         (forward equation)
#   theta_k     = softmax(alpha + Beta * z_k)     (multinomial logistic)
#
# Covariates z_k: SA1-level census demographics (SEIFA, income,
#   education, age, tenure, etc.) centred and scaled.

library(cmdstanr)
library(posterior)
library(dplyr)
library(tidyr)
library(ggplot2)
library(here)

# -------------------------------------------------------
# 1. Prepare covariates
# -------------------------------------------------------

prepare_covariates <- function(sa1_data,
                                covariate_cols,
                                sa1_id_col = "sa1_code") {
  # sa1_data:       data frame with one row per SA1
  # covariate_cols: character vector of column names to use
  # Returns:        K x Q matrix, centred and scaled

  stopifnot(all(covariate_cols %in% names(sa1_data)))

  Z_raw <- as.matrix(sa1_data[, covariate_cols])

  # Centre and scale each covariate
  Z <- scale(Z_raw)

  # Store centering/scaling for back-transformation
  attr(Z, "center") <- attr(Z, "scaled:center")
  attr(Z, "scale")  <- attr(Z, "scaled:scale")
  attr(Z, "colnames") <- covariate_cols
  rownames(Z) <- sa1_data[[sa1_id_col]]

  cat(sprintf("Covariates: %d SA1s x %d predictors\n", nrow(Z), ncol(Z)))
  cat("Covariate names:", paste(covariate_cols, collapse=", "), "\n")
  cat("Missing values:", sum(is.na(Z)), "\n")

  Z
}

# -------------------------------------------------------
# 2. Prepare Stan data
# -------------------------------------------------------

prepare_stan_data <- function(A_raw,
                               V_counts,
                               Z,
                               venue_types       = NULL,
                               use_venue_effects = TRUE,
                               sigma_alpha       = 2.5,
                               sigma_beta        = 1.0,
                               sigma_delta       = 0.5,
                               sigma_reg         = 1.0) {

  J <- nrow(A_raw); K <- ncol(A_raw); P <- ncol(V_counts)
  Q <- ncol(Z)

  # Verify SA1 alignment
  stopifnot(nrow(Z) == K)

  # Row sum compatibility check
  n_j_A <- rowSums(A_raw)
  n_j_V <- rowSums(V_counts)
  if (max(abs(n_j_A - n_j_V)) > 0) {
    warning(sprintf("Max row sum discrepancy: %d votes",
                    max(abs(n_j_A - n_j_V))))
  }

  # Venue types (default: all ordinary booths = type 1)
  if (is.null(venue_types)) {
    venue_types <- rep(1L, J)
    use_venue_effects <- FALSE
    cat("No venue types supplied; venue effects disabled\n")
  }

  n_venue_types <- length(unique(venue_types))

  list(
    J               = J,
    K               = K,
    P               = P,
    Q               = Q,
    A_raw           = A_raw,
    V               = V_counts,
    Z               = Z,
    venue_type      = as.integer(venue_types),
    n_venue_types   = n_venue_types,
    sigma_alpha     = sigma_alpha,
    sigma_beta      = sigma_beta,
    sigma_delta     = sigma_delta,
    sigma_reg       = sigma_reg,
    use_venue_effects = as.integer(use_venue_effects)
  )
}

# -------------------------------------------------------
# 3. Fit model
# -------------------------------------------------------

fit_sa1_model <- function(stan_data,
                           stan_file       = here("analysis/sa1/sa1_model.stan"),
                           chains          = 4,
                           iter_warmup     = 1000,
                           iter_sampling   = 1000,
                           adapt_delta     = 0.90,
                           max_treedepth   = 12,
                           parallel_chains = 4,
                           seed            = 42,
                           init            = 2,
                           show_exceptions = FALSE) {

  cat(sprintf(
    "\nFitting SA1 model: J=%d, K=%d, P=%d, Q=%d\n",
    stan_data$J, stan_data$K, stan_data$P, stan_data$Q
  ))
  cat(sprintf(
    "Free parameters: %d intercepts + %d coefficients",
    stan_data$P - 1,
    (stan_data$P - 1) * stan_data$Q
  ))
  if (stan_data$use_venue_effects) {
    cat(sprintf(" + %d venue effects",
                (stan_data$P - 1) * stan_data$n_venue_types))
  }
  cat("\n\n")

  mod <- cmdstan_model(stan_file)

  fit <- mod$sample(
    data             = stan_data,
    chains           = chains,
    iter_warmup      = iter_warmup,
    iter_sampling    = iter_sampling,
    adapt_delta      = adapt_delta,
    max_treedepth    = max_treedepth,
    parallel_chains  = parallel_chains,
    seed             = seed,
    init             = init,
    show_exceptions  = show_exceptions,
    refresh          = 200
  )

  fit
}

# -------------------------------------------------------
# 4. MCMC diagnostics
# -------------------------------------------------------

model_diagnostics <- function(fit, stan_data) {

  cat("=== MCMC Diagnostics ===\n")
  diag <- fit$diagnostic_summary(quiet = TRUE)
  cat(sprintf("Divergences:        %d\n", sum(diag$num_divergent)))
  cat(sprintf("Max treedepth hits: %d\n", sum(diag$num_max_treedepth)))
  cat(sprintf("Min E-BFMI:         %.3f\n", min(diag$ebfmi)))

  # R-hat and ESS for key parameters
  summ <- fit$summary(
    variables = c("alpha", "Beta", "theta_division"),
    .cores    = 4
  )

  cat(sprintf("\nR-hat range (alpha, Beta): [%.3f, %.3f]\n",
              min(summ$rhat, na.rm=TRUE),
              max(summ$rhat, na.rm=TRUE)))
  cat(sprintf("ESS bulk range:            [%.0f, %.0f]\n",
              min(summ$ess_bulk, na.rm=TRUE),
              max(summ$ess_bulk, na.rm=TRUE)))
  cat(sprintf("Params with R-hat > 1.01:  %d / %d\n",
              sum(summ$rhat > 1.01, na.rm=TRUE), nrow(summ)))

  invisible(summ)
}

# -------------------------------------------------------
# 5. Extract SA1-level estimates
# -------------------------------------------------------

extract_sa1_estimates <- function(fit,
                                   stan_data,
                                   party_names = NULL,
                                   sa1_ids     = NULL) {

  J <- stan_data$J; K <- stan_data$K; P <- stan_data$P

  if (is.null(party_names))
    party_names <- paste0("Party", seq_len(P))
  if (is.null(sa1_ids))
    sa1_ids <- paste0("SA1_", seq_len(K))

  # Extract Theta_k draws: S x K x P
  draws_df <- fit$draws(variables = "Theta_k", format = "draws_df")
  S        <- nrow(draws_df)

  Theta_k <- array(NA_real_, c(S, K, P),
                   dimnames = list(NULL, sa1_ids, party_names))

  for (k in seq_len(K)) {
    for (p in seq_len(P)) {
      vname <- sprintf("Theta_k[%d,%d]", k, p)
      if (vname %in% names(draws_df))
        Theta_k[, k, p] <- draws_df[[vname]]
    }
  }

  # Posterior summaries
  theta_mean  <- apply(Theta_k, c(2,3), mean)
  theta_sd    <- apply(Theta_k, c(2,3), sd)
  theta_q025  <- apply(Theta_k, c(2,3), quantile, 0.025)
  theta_q975  <- apply(Theta_k, c(2,3), quantile, 0.975)

  # PRAE for comparison
  n_j   <- rowSums(stan_data$A_raw)
  n_k   <- colSums(stan_data$A_raw)
  A     <- sweep(stan_data$A_raw, 1, n_j, "/")
  B_mat <- t(sweep(stan_data$A_raw, 2, n_k, "/"))
  Y     <- sweep(stan_data$V, 1, n_j, "/")
  Theta_prae <- B_mat %*% Y

  # Long-format summary data frame
  estimates <- expand.grid(
    sa1   = sa1_ids,
    party = party_names,
    KEEP.OUT.ATTRS = FALSE
  ) |>
    as_tibble() |>
    mutate(
      n_k      = n_k[match(sa1, sa1_ids)],
      mean     = as.vector(theta_mean),
      sd       = as.vector(theta_sd),
      lo       = as.vector(theta_q025),
      hi       = as.vector(theta_q975),
      ci_width = hi - lo,
      prae     = as.vector(Theta_prae),
      delta    = mean - prae
    )

  list(
    draws      = Theta_k,
    summary    = estimates,
    theta_prae = Theta_prae,
    theta_mean = theta_mean
  )
}

# -------------------------------------------------------
# 6. Covariate coefficient summaries
# -------------------------------------------------------

extract_covariate_effects <- function(fit,
                                       stan_data,
                                       party_names    = NULL,
                                       covariate_names = NULL) {

  P <- stan_data$P; Q <- stan_data$Q

  if (is.null(party_names))
    party_names <- paste0("Party", seq_len(P))
  if (is.null(covariate_names))
    covariate_names <- paste0("Z", seq_len(Q))

  # Extract Beta draws: (P-1) x Q
  beta_summ <- fit$summary(
    variables = "Beta",
    .cores    = 4
  ) |>
    mutate(
      p_idx = as.integer(sub("Beta\\[(\\d+),(\\d+)\\]", "\\1", variable)),
      q_idx = as.integer(sub("Beta\\[(\\d+),(\\d+)\\]", "\\2", variable)),
      party = party_names[p_idx],
      covariate = covariate_names[q_idx]
    )

  # Print coefficient table
  cat("\n=== Covariate Effects (posterior mean [95% CI]) ===\n")
  cat(sprintf("%-20s", "Covariate"))
  for (p in seq_len(P-1)) cat(sprintf(" %12s", party_names[p]))
  cat("\n")

  for (q in seq_len(Q)) {
    cat(sprintf("%-20s", covariate_names[q]))
    for (p in seq_len(P-1)) {
      row <- beta_summ |>
        filter(p_idx == p, q_idx == q)
      cat(sprintf(" %5.2f[%5.2f,%5.2f]",
                  row$mean, row$q5, row$q95))
    }
    cat("\n")
  }

  invisible(beta_summ)
}

# -------------------------------------------------------
# 7. Plots
# -------------------------------------------------------

plot_sa1_estimates <- function(estimates,
                                party_sel  = NULL,
                                n_show     = 60,
                                title      = NULL) {

  df <- estimates$summary

  if (!is.null(party_sel))
    df <- df |> filter(party %in% party_sel)

  # Sample SA1s to show
  sa1_show <- df |>
    distinct(sa1, n_k) |>
    slice(round(seq(1, n(), length.out = min(n_show, n())))) |>
    pull(sa1)

  df <- df |>
    filter(sa1 %in% sa1_show) |>
    group_by(party) |>
    arrange(mean) |>
    mutate(rank = row_number()) |>
    ungroup()

  ggplot(df, aes(x = rank)) +
    geom_linerange(aes(ymin = lo, ymax = hi),
                   colour = "steelblue", alpha = 0.5, linewidth = 0.4) +
    geom_point(aes(y = mean), size = 0.7, colour = "steelblue") +
    geom_point(aes(y = prae), shape = 4, size = 1.0,
               colour = "red", alpha = 0.6) +
    facet_wrap(~party, scales = "free_y") +
    labs(
      x       = "SA1 (ordered by posterior mean)",
      y       = "Vote share",
      title   = title %||% "SA1-level posterior estimates",
      caption = "Blue = posterior mean + 95% CI; red X = PRAE"
    ) +
    theme_minimal(base_size = 11)
}

plot_covariate_effects <- function(fit, stan_data,
                                    party_names     = NULL,
                                    covariate_names = NULL) {

  P <- stan_data$P; Q <- stan_data$Q

  if (is.null(party_names))
    party_names <- paste0("Party", seq_len(P))
  if (is.null(covariate_names))
    covariate_names <- paste0("Z", seq_len(Q))

  beta_draws <- fit$draws(variables = "Beta", format = "draws_df")

  # Reshape to long format
  beta_long <- beta_draws |>
    select(starts_with("Beta")) |>
    pivot_longer(everything(), names_to = "variable", values_to = "value") |>
    mutate(
      p_idx     = as.integer(sub("Beta\\[(\\d+),(\\d+)\\]", "\\1", variable)),
      q_idx     = as.integer(sub("Beta\\[(\\d+),(\\d+)\\]", "\\2", variable)),
      party     = party_names[p_idx],
      covariate = covariate_names[q_idx]
    )

  # Posterior mean + 95% CI
  beta_summ <- beta_long |>
    group_by(party, covariate) |>
    summarise(
      mean = mean(value),
      lo   = quantile(value, 0.025),
      hi   = quantile(value, 0.975),
      .groups = "drop"
    )

  ggplot(beta_summ,
         aes(x = mean, y = covariate,
             xmin = lo, xmax = hi,
             colour = mean > 0)) +
    geom_vline(xintercept = 0, lty = 2, alpha = 0.5) +
    geom_pointrange(size = 0.4) +
    scale_colour_manual(values = c("TRUE"  = "steelblue",
                                   "FALSE" = "coral"),
                        guide = "none") +
    facet_wrap(~party) +
    labs(
      x     = "Coefficient (log-odds scale)",
      y     = NULL,
      title = "SA1-level covariate effects on vote shares"
    ) +
    theme_minimal(base_size = 11)
}

# -------------------------------------------------------
# 8. Main pipeline
# -------------------------------------------------------

run_sa1_model <- function(A_raw,
                           V_counts,
                           sa1_data,
                           covariate_cols,
                           sa1_id_col        = "sa1_code",
                           venue_types       = NULL,
                           use_venue_effects = FALSE,
                           party_names       = NULL,
                           stan_file         = here("analysis/sa1/sa1_model.stan"),
                           sigma_alpha       = 2.5,
                           sigma_beta        = 1.0,
                           sigma_delta       = 0.5,
                           sigma_reg         = 1.0,
                           chains            = 4,
                           iter_warmup       = 1000,
                           iter_sampling     = 1000,
                           adapt_delta       = 0.90,
                           max_treedepth     = 12,
                           parallel_chains   = 4,
                           seed              = 42) {

  J <- nrow(A_raw); K <- ncol(A_raw); P <- ncol(V_counts)
  if (is.null(party_names))
    party_names <- colnames(V_counts) %||% paste0("Party", seq_len(P))

  sa1_ids <- sa1_data[[sa1_id_col]]

  # ---- Prepare covariates ------------------------------------
  Z <- prepare_covariates(sa1_data, covariate_cols, sa1_id_col)

  # ---- Prepare Stan data -------------------------------------
  stan_data <- prepare_stan_data(
    A_raw             = A_raw,
    V_counts          = V_counts,
    Z                 = Z,
    venue_types       = venue_types,
    use_venue_effects = use_venue_effects,
    sigma_alpha       = sigma_alpha,
    sigma_beta        = sigma_beta,
    sigma_delta       = sigma_delta,
    sigma_reg         = sigma_reg
  )

  # ---- Fit model ---------------------------------------------
  fit <- fit_sa1_model(
    stan_data       = stan_data,
    stan_file       = stan_file,
    chains          = chains,
    iter_warmup     = iter_warmup,
    iter_sampling   = iter_sampling,
    adapt_delta     = adapt_delta,
    max_treedepth   = max_treedepth,
    parallel_chains = parallel_chains,
    seed            = seed
  )

  # ---- Diagnostics -------------------------------------------
  diag_summ <- model_diagnostics(fit, stan_data)

  # ---- Extract estimates -------------------------------------
  estimates <- extract_sa1_estimates(
    fit, stan_data,
    party_names = party_names,
    sa1_ids     = sa1_ids
  )

  # ---- Covariate effects -------------------------------------
  covariate_names <- covariate_cols
  beta_summ <- extract_covariate_effects(
    fit, stan_data,
    party_names     = party_names,
    covariate_names = covariate_names
  )

  # ---- Plots -------------------------------------------------
  p1 <- plot_sa1_estimates(estimates,
                            title = "SA1-level vote share estimates")
  p2 <- plot_covariate_effects(fit, stan_data,
                                party_names     = party_names,
                                covariate_names = covariate_names)

  list(
    fit        = fit,
    stan_data  = stan_data,
    Z          = Z,
    estimates  = estimates,
    beta_summ  = beta_summ,
    diag_summ  = diag_summ,
    plots      = list(sa1 = p1, coef = p2)
  )
}

# -------------------------------------------------------
# 9. Example usage
# -------------------------------------------------------

if (FALSE) {

  load(here("data/t_wentworth_mat_adjusted.RData"), verbose = TRUE)
  n_k <- colSums(A_raw)

  cat("Loading data and covariates...\n")
  # load covariates ----------------------------------------------
  covars <- fst::read_fst(here("common_data/Census/2021/SA1/sa1_all_covariates.fst"))

  tmp <- covars |> 
    dplyr::select(SA1, sa1_jewish, sa1_professional,
                  sa1_no_religion, Median_age_persons_G02, sa1_lanp) |> 
    dplyr::filter(SA1 %in% colnames(A_raw)) |> 
    arrange(match(SA1, colnames(A_raw)))

  ## pull in SA1 indigenous (2-column: SA1, sa1_indigenous)
  sa1_indigenous_cov <- read_csv(here("common_data/Census/2021/SA1/SA1_INGP.csv"), skip = 10,
                                 show_col_types = FALSE) |>
    rename(SA1 = 1) |>
    slice(-1) |>
    filter(SA1 != "Total") |>
    mutate(
      sa1_indigenous = if_else(
        Total == 0, NA_real_,
        (Aboriginal + `Torres Strait Islander` +
           `Both Aboriginal and Torres Strait Islander`) / Total
      )
    ) |>
    filter(SA1 %in% colnames(A_raw)) |>
    dplyr::select(SA1, sa1_indigenous)


  load(here("common_data","Census","2021","SA1","sa1_covariates_imputed.RData"),verbose=TRUE)
  tmp <- tmp |>
    left_join(
      sa1_covariates |> 
        dplyr::select(SA1, sa1_jewish = jewish, sa1_professional = professional, sa1_no_religion = noreligion),
      by = "SA1",
      suffix = c("", "_imputed")
    ) |>
    mutate(
      sa1_jewish       = if_else(is.na(sa1_jewish),       sa1_jewish_imputed,       sa1_jewish),
      sa1_professional = if_else(is.na(sa1_professional), sa1_professional_imputed, sa1_professional),
      sa1_no_religion  = if_else(is.na(sa1_no_religion),  sa1_no_religion_imputed,  sa1_no_religion)
    ) |>
    left_join(sa1_indigenous_cov, by = "SA1") |>
    dplyr::select(SA1, sa1_jewish, sa1_professional,
                  sa1_no_religion, Median_age_persons_G02, sa1_lanp, sa1_indigenous) |>
    arrange(match(SA1, colnames(A_raw))) |> 
    mutate(Median_age_persons_G02 = if_else(Median_age_persons_G02 == 0, NA_real_, Median_age_persons_G02))


  # GAM-based imputation for any remaining NAs (sa1_lanp, and the zero age SA1)
  if (anyNA(tmp)) {
    tmp_df <- as.data.frame(tmp |> dplyr::select(-SA1))
    for (col_nm in colnames(tmp_df)) {
      na_idx <- is.na(tmp_df[[col_nm]])
      if (!any(na_idx)) next
      pred_cols <- setdiff(colnames(tmp_df), col_nm)
      ok <- complete.cases(tmp_df[, c(col_nm, pred_cols)])
      form <- as.formula(paste(
        col_nm, "~",
        paste(sprintf("s(%s)", pred_cols), collapse = " + ")
      ))
      m_imp <- mgcv::gam(form, data = tmp_df[ok, ], family = gaussian())
      tmp_df[na_idx, col_nm] <- predict(m_imp, newdata = tmp_df[na_idx, , drop = FALSE])
      cat(sprintf("  GAM-imputed %d NA(s) in %s\n", sum(na_idx), col_nm))
    }
  }

  # Fallback: any SA1 still all-NA after GAM imputation (e.g. non-residential ghost
  # SA1 with zero usual residents and no Census data) gets column means — i.e. the
  # average covariate profile, which becomes 0 after standardisation.
  if (anyNA(tmp_df)) {
    col_means <- colMeans(tmp_df, na.rm = TRUE)
    for (j in seq_len(ncol(tmp_df))) {
      still_na <- is.na(tmp_df[, j])
      if (any(still_na)) {
        tmp_df[still_na, j] <- col_means[j]
        cat(sprintf("  Mean-imputed %d SA1(s) still NA in %s after GAM\n",
                    sum(still_na), colnames(tmp_df)[j]))
      }
    }
  }

  tmp <- bind_cols(SA1 = tmp$SA1, as_tibble(tmp_df))


  # Venue type mapping (adjust to match your polling place names)
  # venue_map: maps venue-type labels to integer codes 1..n_venue_types
  # Adjust the names to match the venue categories in your polling place data.
  venue_map <- c(
    "ordinary"    = 1L,
    "ppvc"        = 2L,
    "postal"      = 3L,
    "absent"      = 4L,   # distinct: skews ALP/GRN +8pp, Teal/LP -10pp vs ordinary
    "pre-poll"    = 1L,
    "provisional" = 1L,
    "other"       = 1L
  )

  pp_names <- dimnames(V_counts)[[1]]

  # pp_venue_type is a character vector of length J giving each polling
  # place's venue category; venue_map translates it to integer codes
  classify_venue <- function(pp_names) {
    vt <- rep("ordinary", length(pp_names))
    vt[grepl("PPVC",        pp_names, ignore.case = TRUE)] <- "ppvc"
    vt[grepl("Postal",      pp_names, ignore.case = TRUE)] <- "postal"
    vt[grepl("Pre.?Poll",   pp_names, ignore.case = TRUE)] <- "pre-poll"
    vt[grepl("Absent",      pp_names, ignore.case = TRUE)] <- "absent"
    vt[grepl("Provisional", pp_names, ignore.case = TRUE)] <- "provisional"
    vt[grepl("Hospital|Mobile|Team", pp_names, ignore.case = TRUE)] <- "other"
    vt
  }
  cat("classify_venue defined\n")

  pp_venue_type <- classify_venue(rownames(A_raw))
  venue_type    <- venue_map[pp_venue_type]

  # Sanity check: every polling place got a valid code
  stopifnot(!any(is.na(venue_type)))
  table(pp_venue_type,venue_type)
  


  result <- run_sa1_model(
    A_raw             = A_raw,
    V_counts          = V_counts,
    sa1_data          = tmp,     # data frame with SA1 covariates
    covariate_cols    = "sa1_professional",
    sa1_id_col        = "SA1",
    venue_types       = venue_types,
    use_venue_effects = TRUE,
    party_names       = colnames(V_counts),
    sigma_alpha       = 2.5,
    sigma_beta        = 1.0,
    sigma_delta       = 0.5,
    sigma_reg         = 1.0,
    chains            = 4,
    iter_warmup       = 1000,
    iter_sampling     = 1000,
    adapt_delta       = 0.92,
    max_treedepth     = 12,
    parallel_chains   = 4
  )

  print(result$plots$sa1)
  print(result$plots$coef)

  # Save
  saveRDS(result$estimates$draws,
          here("output/theta_k_posterior.rds"))
  result$fit$save_object(
    here("output/sa1_model_fit.rds")
  )

  # Stan diagnostics
  result$fit$cmdstan_diagnose()
}
