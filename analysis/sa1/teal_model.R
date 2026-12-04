# teal_model.R
#
# Fit teal_model.stan: scalar hierarchical model for Teal vote shares.
#
# Usage:
#   source(here("analysis/sa1/teal_model.R"))
#   stan_data <- prepare_teal_stan_data(A_raw, V_counts, Z_with_intercept, venue_type)
#   teal_fit  <- fit_teal_model(stan_data)
#   est       <- extract_teal_estimates(teal_fit, A_raw)

library(cmdstanr)
library(posterior)
library(tidyverse)
library(here)

# -------------------------------------------------------
# 1. Prepare Stan data
# -------------------------------------------------------

prepare_teal_stan_data <- function(
    A_raw,
    V_counts,
    X,                  # K x Q covariate matrix (include intercept column if wanted)
    venue_type,
    teal_col    = "Teal",
    sigma_beta  = 2.0,
    sigma_sigma = 1.0,
    sigma_omega = 1.0,
    sigma_delta = 0.5
) {
  J <- nrow(A_raw); K <- ncol(A_raw)
  n_j <- as.integer(rowSums(A_raw))
  n_k <- as.integer(colSums(A_raw))

  # Observed Teal counts
  y_teal <- as.integer(V_counts[, teal_col])

  # Sparse active pairs
  pairs    <- which(A_raw > 0, arr.ind = TRUE)
  active_j <- as.integer(pairs[, 1])
  active_k <- as.integer(pairs[, 2])
  A_jk     <- A_raw[pairs]
  N_active <- nrow(pairs)

  cat(sprintf("Teal model: J=%d  K=%d  N_active=%d  Q=%d\n",
              J, K, N_active, ncol(X)))
  cat(sprintf("Teal votes: min=%d  median=%.0f  max=%d  total=%d\n",
              min(y_teal), median(y_teal), max(y_teal), sum(y_teal)))

  n_venue_types <- length(unique(venue_type))

  list(
    J             = J,
    K             = K,
    Q             = ncol(X),
    N_active      = N_active,
    n_venue_types = n_venue_types,
    active_j      = active_j,
    active_k      = active_k,
    A_jk          = A_jk,
    y_teal        = y_teal,
    n_j           = n_j,
    venue_type    = as.integer(venue_type),
    X             = X,
    n_k           = n_k,
    sigma_beta    = sigma_beta,
    sigma_sigma   = sigma_sigma,
    sigma_omega   = sigma_omega,
    sigma_delta   = sigma_delta
  )
}

# -------------------------------------------------------
# 2. Initial values (optional warm-start from MCEM)
# -------------------------------------------------------

make_teal_stan_init <- function(stan_data, mcem_fit = NULL, teal_col = 5L) {
  # teal_col: which column of Eta_k corresponds to Teal (1-indexed among P-1)

  K        <- stan_data$K
  Q        <- stan_data$Q
  N_active <- stan_data$N_active
  nv       <- stan_data$n_venue_types

  if (!is.null(mcem_fit)) {
    # Warm-start: initialise alpha_k from MCEM Eta_k Teal column
    alpha_k_init <- mcem_fit$Eta_k[, teal_col]

    # Initialise beta via weighted OLS of alpha_k on X
    w       <- stan_data$n_k / sum(stan_data$n_k)
    X       <- stan_data$X
    beta_init <- as.vector(solve(t(X) %*% diag(w) %*% X, t(X) %*% (w * alpha_k_init)))

    # zeta_k: residuals / sigma
    resid      <- alpha_k_init - as.vector(X %*% beta_init)
    sigma_init <- max(sd(resid), 0.05)
    zeta_k_init <- resid / sigma_init

    # Delta: from MCEM fit (Teal row, non-reference venues)
    delta_free_init <- if (nv > 1L)
      as.vector(mcem_fit$Delta[teal_col, 2:nv])
    else
      numeric(0)

    omega_init <- max(sqrt(diag(mcem_fit$omega)[teal_col]), 0.05)

  } else {
    beta_init       <- rep(0.0, Q)
    zeta_k_init     <- rep(0.0, K)
    sigma_init      <- 0.3
    omega_init      <- 0.2
    delta_free_init <- rep(0.0, max(0L, nv - 1L))
  }

  function() list(
    beta       = beta_init,
    sigma      = sigma_init,
    zeta_k     = zeta_k_init,
    omega      = omega_init,
    z_n        = rep(0.0, N_active),
    delta_free = delta_free_init
  )
}

# -------------------------------------------------------
# 3. Fit
# -------------------------------------------------------

fit_teal_model <- function(
    stan_data,
    stan_file       = here("analysis/sa1/teal_model.stan"),
    init            = NULL,
    chains          = 4L,
    iter_warmup     = 500L,
    iter_sampling   = 1000L,
    adapt_delta     = 0.90,
    max_treedepth   = 10L,
    parallel_chains = 4L,
    seed            = 3817L
) {
  mod <- cmdstan_model(stan_file)

  mod$sample(
    data             = stan_data,
    init             = init,
    chains           = chains,
    iter_warmup      = iter_warmup,
    iter_sampling    = iter_sampling,
    adapt_delta      = adapt_delta,
    max_treedepth    = max_treedepth,
    parallel_chains  = parallel_chains,
    seed             = seed,
    refresh          = 100L
  )
}

# -------------------------------------------------------
# 4. Extract estimates
# -------------------------------------------------------

extract_teal_estimates <- function(fit, A_raw, sa1_ids = NULL) {
  K       <- ncol(A_raw)
  n_k     <- colSums(A_raw)
  sa1_ids <- sa1_ids %||% colnames(A_raw) %||% paste0("SA1_", seq_len(K))

  draws_df <- fit$draws(variables = "theta_k", format = "draws_df")

  theta_mat <- sapply(seq_len(K), function(k) {
    draws_df[[sprintf("theta_k[%d]", k)]]
  })

  # PRAE flat baseline for Teal
  n_j        <- rowSums(A_raw)
  B_mat      <- t(sweep(A_raw, 2, n_k, "/"))
  teal_prae  <- as.vector(B_mat %*% (V_counts[, "Teal"] / n_j))

  tibble(
    sa1      = sa1_ids,
    n_k      = as.integer(n_k),
    mean     = colMeans(theta_mat),
    sd       = apply(theta_mat, 2, sd),
    lo       = apply(theta_mat, 2, quantile, 0.025),
    hi       = apply(theta_mat, 2, quantile, 0.975),
    ci_width = hi - lo,
    prae     = teal_prae
  )
}

# -------------------------------------------------------
# 5. HSGP data preparation (for teal_model_gp.stan)
# -------------------------------------------------------

prepare_teal_gp_stan_data <- function(
    A_raw,
    V_counts,
    X_cov,              # K x D covariate matrix (NO intercept; must be scaled/centred)
    venue_type,
    M           = 10L,  # basis functions per covariate
    L_gp        = 5.0,  # domain boundary; 5 covers +/-3 SD comfortably
    teal_col    = "Teal",
    sigma_sigma = 1.0,
    sigma_omega = 1.0,
    sigma_delta = 0.5
) {
  J <- nrow(A_raw); K <- ncol(A_raw); D <- ncol(X_cov)
  stopifnot(nrow(X_cov) == K)

  n_j <- as.integer(rowSums(A_raw))
  n_k <- as.integer(colSums(A_raw))

  y_teal <- as.integer(V_counts[, teal_col])

  pairs    <- which(A_raw > 0, arr.ind = TRUE)
  active_j <- as.integer(pairs[, 1])
  active_k <- as.integer(pairs[, 2])
  A_jk     <- A_raw[pairs]

  n_venue_types <- length(unique(venue_type))

  cat(sprintf("GP Teal model: K=%d  D=%d  M=%d  L=%.1f  (%d GP coefficients)\n",
              K, D, M, L_gp, D * M))

  list(
    J             = J,
    K             = K,
    D             = D,
    M             = M,
    L_gp          = L_gp,
    N_active      = nrow(pairs),
    n_venue_types = n_venue_types,
    active_j      = active_j,
    active_k      = active_k,
    A_jk          = A_jk,
    X_cov         = X_cov,
    y_teal        = y_teal,
    n_j           = n_j,
    venue_type    = as.integer(venue_type),
    n_k           = n_k,
    sigma_sigma   = sigma_sigma,
    sigma_omega   = sigma_omega,
    sigma_delta   = sigma_delta
  )
}

make_teal_gp_stan_init <- function(stan_data_gp, teal_fit_linear = NULL) {
  # Warm-start from the linear teal_fit if available; otherwise vague defaults
  D        <- stan_data_gp$D
  M        <- stan_data_gp$M
  N_active <- stan_data_gp$N_active
  nv       <- stan_data_gp$n_venue_types

  if (!is.null(teal_fit_linear)) {
    int_init   <- teal_fit_linear$summary("beta")$mean[1]
    sigma_init <- teal_fit_linear$summary("sigma")$mean
    omega_init <- teal_fit_linear$summary("omega")$mean
    delta_init <- if (nv > 1L)
      teal_fit_linear$summary("delta_free")$mean
    else
      numeric(0)
  } else {
    int_init   <- -1.0
    sigma_init <- 0.3
    omega_init <- 0.5
    delta_init <- rep(0.0, max(0L, nv - 1L))
  }

  function() list(
    intercept  = int_init,
    alpha_gp   = rep(0.5, D),
    rho_gp     = rep(1.0, D),
    z_gp       = lapply(seq_len(D), \(d) rep(0.0, M)),
    sigma      = sigma_init,
    zeta_k     = rep(0.0, stan_data_gp$K),
    omega      = omega_init,
    z_n        = rep(0.0, N_active),
    delta_free = delta_init
  )
}

fit_teal_gp_model <- function(
    stan_data_gp,
    stan_file       = here("analysis/sa1/teal_model_gp.stan"),
    init            = NULL,
    chains          = 4L,
    iter_warmup     = 500L,
    iter_sampling   = 1000L,
    adapt_delta     = 0.90,
    max_treedepth   = 10L,
    parallel_chains = 4L,
    seed            = 6204L
) {
  mod <- cmdstan_model(stan_file)
  mod$sample(
    data             = stan_data_gp,
    init             = init,
    chains           = chains,
    iter_warmup      = iter_warmup,
    iter_sampling    = iter_sampling,
    adapt_delta      = adapt_delta,
    max_treedepth    = max_treedepth,
    parallel_chains  = parallel_chains,
    seed             = seed,
    refresh          = 100L
  )
}

# -------------------------------------------------------
# 6. Example usage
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
    dplyr::select(-SA1) |> 
    as.matrix()

  # Median age == 0 is a Census artefact (non-residential SA1); treat as missing
  tmp[tmp[, "Median_age_persons_G02"] == 0, "Median_age_persons_G02"] <- NA

  # GAM-based imputation for any remaining NAs (sa1_lanp, and the zero age SA1)
  if (anyNA(tmp)) {
    tmp_df <- as.data.frame(tmp)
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
    tmp <- as.matrix(tmp_df)
  }

  # Fallback: any SA1 still all-NA after GAM imputation (e.g. non-residential ghost
  # SA1 with zero usual residents and no Census data) gets column means — i.e. the
  # average covariate profile, which becomes 0 after standardisation.
  if (anyNA(tmp)) {
    col_means <- colMeans(tmp, na.rm = TRUE)
    for (j in seq_len(ncol(tmp))) {
      still_na <- is.na(tmp[, j])
      if (any(still_na)) {
        tmp[still_na, j] <- col_means[j]
        cat(sprintf("  Mean-imputed %d SA1(s) still NA in %s after GAM\n",
                    sum(still_na), colnames(tmp)[j]))
      }
    }
  }

  # Z must include an intercept column for the regression
  # Columns: intercept, professional for now
  Z_with_intercept <- cbind(1, 
    scale(tmp[, 
      c("sa1_jewish", 
        #"sa1_no_religion", 
        "sa1_professional", 
        "Median_age_persons_G02", 
        #"sa1_lanp", 
        "sa1_indigenous"
      )]))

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
  
  venue_type <- venue_map[tolower(pp_venue_type)]  # integer codes

  venue_type <- venue_map[classify_venue(rownames(A_raw))]

  venue_type <- venue_map[tolower(pp_venue_type)]  # integer codes

  stan_data <- prepare_teal_stan_data(
    A_raw      = A_raw,
    V_counts   = V_counts,
    X          = Z_with_intercept,
    venue_type = venue_type
  )

  init_fn <- make_teal_stan_init(stan_data, mcem_fit = fit)

  teal_fit <- fit_teal_model(
    stan_data       = stan_data,
    init            = init_fn,
    chains          = 4L,
    iter_warmup     = 500L,
    iter_sampling   = 1000L,
    adapt_delta     = 0.92,
    parallel_chains = 4L
  )

  teal_fit$diagnostic_summary()

  est <- extract_teal_estimates(teal_fit, A_raw)
  est |> arrange(desc(mean))

  est <- left_join(
    est,
    bind_cols(SA1 = colnames(A_raw), as_tibble(Z_with_intercept[, -1])),
    by = "SA1")

  # ---- GP model -------------------------------------------
  # X_cov: drop the intercept column from Z_with_intercept
  X_cov <- Z_with_intercept[, -1, drop = FALSE]

  stan_data_gp <- prepare_teal_gp_stan_data(
    A_raw      = A_raw,
    V_counts   = V_counts,
    X_cov      = X_cov,
    venue_type = venue_type,
    M          = 10L,
    L_gp       = 5.0
  )

  gp_init <- make_teal_gp_stan_init(stan_data_gp, teal_fit_linear = teal_fit)

  teal_gp_fit <- fit_teal_gp_model(
    stan_data_gp    = stan_data_gp,
    init            = gp_init,
    chains          = 8L,
    iter_warmup     = 500L,
    iter_sampling   = 1000L,
    adapt_delta     = 0.92,
    max_treedepth   = 18L,
    parallel_chains = 8L
  )

  teal_gp_fit$diagnostic_summary()

}

teal_fit$summary(variables = c("beta", paste0("theta_k[", sel_idx, "]"),
                                "delta", "sigma", "omega")) |>
  dplyr::select(variable, mean, sd, q5, q95, rhat, ess_bulk) |>
  dplyr::mutate(dplyr::across(where(is.double), \(x) round(x, 3)))

teal_gp_fit$summary(variables = c(paste0("theta_k[", sel_idx, "]"),
                                "delta", "sigma", "omega")) |>
  dplyr::select(variable, mean, sd, q5, q95, rhat, ess_bulk) |>
  dplyr::mutate(dplyr::across(where(is.double), \(x) round(x, 3)))

est_linear <- extract_teal_estimates(teal_fit, A_raw)
est <- extract_teal_estimates(teal_gp_fit, A_raw)
est |> arrange(desc(mean))
est <- left_join(
    est |> rename(SA1 = sa1),
    bind_cols(SA1 = colnames(A_raw), as_tibble(Z_with_intercept[, -1])),
    by = "SA1")

ggplot(
  est,
  aes(x=sa1_jewish,y=mean)
  ) + 
  geom_smooth(
    aes(weight = n_k),
    se=FALSE, 
    method = mgcv::gam, 
    formula = y ~ s(x)
  ) + 
  geom_point(aes(size=n_k)) + 
  theme_minimal()

# delta summary
delta_draws <- teal_gp_fit$draws("delta_free", format = "array")
mcmc_trace(delta_draws) +
  labs(title = "Traceplots: delta_free (venue offsets, logit scale)",
       subtitle = "Ordinary = reference (0); types 2=PPVC, 3=postal, 4=absent") +
  theme_minimal()

# -------------------------------------------------------
# 7. Posterior predictive check: y_rep vs y_actual
# -------------------------------------------------------

plot_pp_check <- function(fit, stan_data, title = "Posterior predictive check: Teal booth counts") {
  require(ggplot2)

  yrep_draws <- fit$draws("y_rep", format = "draws_matrix")
  y_actual   <- stan_data$y_teal
  n_j_vec    <- stan_data$n_j

  yrep_mean <- colMeans(yrep_draws)
  yrep_lo   <- apply(yrep_draws, 2, quantile, 0.025)
  yrep_hi   <- apply(yrep_draws, 2, quantile, 0.975)

  pp_df <- data.frame(
    observed  = y_actual,
    rep_mean  = yrep_mean,
    rep_lo    = yrep_lo,
    rep_hi    = yrep_hi,
    diff      = yrep_mean - y_actual,
    n_j       = n_j_vec,
    obs_share = y_actual / n_j_vec
  )

  covered  <- sum(y_actual >= yrep_lo & y_actual <= yrep_hi)
  diff_sd  <- round(sd(pp_df$diff), 1)
  diff_max <- round(max(abs(pp_df$diff)), 1)

  cat(sprintf("y_rep vs y_actual:\n"))
  cat(sprintf("  Mean diff:       %.2f votes\n", mean(pp_df$diff)))
  cat(sprintf("  SD of diff:      %.1f votes\n",  diff_sd))
  cat(sprintf("  Max |diff|:      %.1f votes\n",  diff_max))
  cat(sprintf("  95%% CI coverage: %d / %d booths\n", covered, nrow(pp_df)))

  sub <- sprintf("SD(residual) = %s votes  |  max |diff| = %s  |  95%% CI coverage: %d/%d",
                 diff_sd, diff_max, covered, nrow(pp_df))

  p1 <- ggplot(pp_df, aes(x = observed, y = rep_mean, size = n_j)) +
    geom_abline(slope = 1, intercept = 0, lty = 2, colour = "grey50") +
    geom_errorbar(aes(ymin = rep_lo, ymax = rep_hi),
                  width = 0, linewidth = 0.3, alpha = 0.4) +
    geom_point(alpha = 0.7) +
    scale_size_continuous(range = c(0.8, 4), guide = "none") +
    labs(x = "Observed Teal votes", y = "y_rep mean + 95% CI",
         title = title, subtitle = sub) +
    theme_minimal()

  p2 <- ggplot(pp_df, aes(x = obs_share, y = diff, size = n_j)) +
    geom_hline(yintercept = 0, lty = 2, colour = "grey50") +
    geom_point(alpha = 0.7) +
    scale_size_continuous(range = c(0.8, 4), guide = "none") +
    labs(x = "Observed Teal share at booth",
         y = "y_rep mean - y_actual (votes)") +
    theme_minimal()

  gridExtra::grid.arrange(p1, p2, ncol = 2)
  invisible(pp_df)
}

plot_pp_check(teal_gp_fit, stan_data_gp, title = "GP model")
