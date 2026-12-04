# mv_model.R
#
# Fit mv_model.stan (linear) and mv_model_gp.stan (additive HSGP):
# multivariate hierarchical models for all-party SA1 vote shares.
#
# Mirrors teal_model.R in structure.
#
# Usage:
#   source(here("analysis/sa1/mv_model.R"))
#
#   # Linear model
#   stan_data   <- prepare_mv_stan_data(A_raw, V_counts, Z_with_intercept, venue_type)
#   init_fn     <- make_mv_stan_init(stan_data, mcem_fit = fit)
#   mv_fit      <- fit_mv_linear(stan_data, init = init_fn)
#
#   # GP model
#   stan_data_gp <- prepare_mv_gp_stan_data(A_raw, V_counts, X_cov, venue_type)
#   init_gp_fn   <- make_mv_gp_stan_init(stan_data_gp, mv_linear_fit = mv_fit)
#   mv_gp_fit    <- fit_mv_gp(stan_data_gp, init = init_gp_fn)
#
#   # Diagnostics and extraction
#   mv_diagnostics(mv_fit)
#   est_mv    <- extract_mv_estimates(mv_fit,    A_raw, V_counts)
#   est_mv_gp <- extract_mv_estimates(mv_gp_fit, A_raw, V_counts)
#   plot_mv_pp_check(mv_fit,    stan_data,    title = "Linear")
#   plot_mv_pp_check(mv_gp_fit, stan_data_gp, title = "GP")

library(cmdstanr)
library(posterior)
library(tidyverse)
library(here)

# -------------------------------------------------------
# 1. Data preparation — linear model
# -------------------------------------------------------

prepare_mv_stan_data <- function(
    A_raw,
    V_counts,
    X,                   # K x Q covariate matrix (include intercept if desired)
    venue_type,
    sigma_beta  = 2.0,
    sigma_Sigma = 1.0,
    sigma_Omega = 1.0,
    sigma_delta = 0.5
) {
  J <- nrow(A_raw); K <- ncol(A_raw); P <- ncol(V_counts)
  n_j <- as.integer(rowSums(A_raw))
  n_k <- as.integer(colSums(A_raw))

  pairs    <- which(A_raw > 0, arr.ind = TRUE)
  active_j <- as.integer(pairs[, 1])
  active_k <- as.integer(pairs[, 2])
  A_jk     <- A_raw[pairs]

  V_int <- matrix(as.integer(V_counts), nrow = J, ncol = P)
  n_venue_types <- length(unique(venue_type))

  cat(sprintf("MV model (linear): J=%d  K=%d  P=%d  Q=%d  N_active=%d\n",
              J, K, P, ncol(X), nrow(pairs)))

  list(
    J             = J,
    K             = K,
    P             = P,
    Q             = ncol(X),
    N_active      = nrow(pairs),
    n_venue_types = n_venue_types,
    active_j      = active_j,
    active_k      = active_k,
    A_jk          = A_jk,
    V             = V_int,
    n_j           = n_j,
    venue_type    = as.integer(venue_type),
    X             = X,
    n_k           = n_k,
    sigma_beta    = sigma_beta,
    sigma_Sigma   = sigma_Sigma,
    sigma_Omega   = sigma_Omega,
    sigma_delta   = sigma_delta
  )
}

# -------------------------------------------------------
# 2. Data preparation — GP model
# -------------------------------------------------------

prepare_mv_gp_stan_data <- function(
    A_raw,
    V_counts,
    X_cov,               # K x D covariate matrix (NO intercept; scaled/centred)
    venue_type,
    M           = 10L,
    L_gp        = 5.0,
    sigma_Sigma = 1.0,
    sigma_Omega = 1.0,
    sigma_delta = 0.5
) {
  J <- nrow(A_raw); K <- ncol(A_raw); P <- ncol(V_counts); D <- ncol(X_cov)
  n_j <- as.integer(rowSums(A_raw))
  n_k <- as.integer(colSums(A_raw))

  pairs    <- which(A_raw > 0, arr.ind = TRUE)
  active_j <- as.integer(pairs[, 1])
  active_k <- as.integer(pairs[, 2])
  A_jk     <- A_raw[pairs]

  V_int <- matrix(as.integer(V_counts), nrow = J, ncol = P)
  n_venue_types <- length(unique(venue_type))

  cat(sprintf("MV model (GP): J=%d  K=%d  P=%d  D=%d  M=%d  N_active=%d  GP coefficients=%d\n",
              J, K, P, D, M, nrow(pairs), D * M * (P - 1L)))

  list(
    J             = J,
    K             = K,
    P             = P,
    D             = D,
    M             = M,
    L_gp          = L_gp,
    N_active      = nrow(pairs),
    n_venue_types = n_venue_types,
    active_j      = active_j,
    active_k      = active_k,
    A_jk          = A_jk,
    V             = V_int,
    n_j           = n_j,
    venue_type    = as.integer(venue_type),
    X_cov         = X_cov,
    n_k           = n_k,
    sigma_Sigma   = sigma_Sigma,
    sigma_Omega   = sigma_Omega,
    sigma_delta   = sigma_delta
  )
}

# -------------------------------------------------------
# 3. Initial values — linear model
# -------------------------------------------------------

make_mv_stan_init <- function(stan_data, mcem_fit = NULL) {
  K  <- stan_data$K
  Q  <- stan_data$Q
  Pm1 <- stan_data$P - 1L
  N_active <- stan_data$N_active
  nv <- stan_data$n_venue_types

  chol_decomp <- function(S) {
    # Decompose (P-1)x(P-1) cov matrix into L_chol (corr) and scale vector
    S  <- (S + t(S)) / 2 + diag(1e-6, nrow(S))
    sc <- sqrt(pmax(diag(S), 1e-4))
    R  <- diag(1/sc) %*% S %*% diag(1/sc)
    R  <- (R + t(R)) / 2; diag(R) <- 1
    list(L = t(chol(R)), scale = sc)
  }

  if (!is.null(mcem_fit)) {
    # Beta: weighted OLS of Eta_k on X
    w    <- stan_data$n_k / sum(stan_data$n_k)
    X    <- stan_data$X
    XWX  <- t(X) %*% diag(w) %*% X
    Beta_init <- matrix(0, Q, Pm1)
    for (p in seq_len(Pm1))
      Beta_init[, p] <- as.vector(solve(XWX, t(X) %*% (w * mcem_fit$Eta_k[, p])))

    sig <- chol_decomp(mcem_fit$sigma)
    om  <- chol_decomp(mcem_fit$omega)

    Delta_free_init <- if (nv > 1L)
      mcem_fit$Delta[, 2:nv, drop = FALSE]
    else
      matrix(0, Pm1, 0)

  } else {
    Beta_init       <- matrix(0, Q, Pm1)
    sig             <- list(L = diag(Pm1), scale = rep(0.3, Pm1))
    om              <- list(L = diag(Pm1), scale = rep(0.3, Pm1))
    Delta_free_init <- matrix(0, Pm1, max(0L, nv - 1L))
  }

  function() list(
    Beta        = Beta_init,
    z_k         = matrix(0, K, Pm1),
    L_Sigma     = sig$L,
    sigma_tau   = sig$scale,
    z_n         = matrix(0, N_active, Pm1),
    L_Omega     = om$L,
    omega_tau   = om$scale,
    Delta_free  = Delta_free_init
  )
}

# -------------------------------------------------------
# 4. Initial values — GP model
# -------------------------------------------------------

make_mv_gp_stan_init <- function(stan_data_gp, mv_linear_fit = NULL, mcem_fit = NULL) {
  K        <- stan_data_gp$K
  D        <- stan_data_gp$D
  M        <- stan_data_gp$M
  Pm1      <- stan_data_gp$P - 1L
  N_active <- stan_data_gp$N_active
  nv       <- stan_data_gp$n_venue_types

  chol_decomp <- function(S) {
    S  <- (S + t(S)) / 2 + diag(1e-6, nrow(S))
    sc <- sqrt(pmax(diag(S), 1e-4))
    R  <- diag(1/sc) %*% S %*% diag(1/sc)
    R  <- (R + t(R)) / 2; diag(R) <- 1
    list(L = t(chol(R)), scale = sc)
  }

  if (!is.null(mcem_fit)) {
    intercept_init  <- colMeans(mcem_fit$Eta_k)
    sig             <- chol_decomp(mcem_fit$sigma)
    om              <- chol_decomp(mcem_fit$omega)
    Delta_free_init <- if (nv > 1L)
      mcem_fit$Delta[, 2:nv, drop = FALSE]
    else
      matrix(0, Pm1, 0)
  } else if (!is.null(mv_linear_fit)) {
    intercept_init  <- mv_linear_fit$summary("Beta")$mean[seq_len(Pm1)]
    sig_s <- mv_linear_fit$summary("sigma_tau")$mean
    om_s  <- mv_linear_fit$summary("omega_tau")$mean
    sig  <- list(L = diag(Pm1), scale = sig_s)
    om   <- list(L = diag(Pm1), scale = om_s)
    Delta_free_init <- if (nv > 1L)
      matrix(mv_linear_fit$summary("Delta_free")$mean, Pm1, nv - 1L)
    else
      matrix(0, Pm1, 0)
  } else {
    intercept_init  <- rep(-1.0, Pm1)
    sig  <- list(L = diag(Pm1), scale = rep(0.3, Pm1))
    om   <- list(L = diag(Pm1), scale = rep(0.3, Pm1))
    Delta_free_init <- matrix(0, Pm1, max(0L, nv - 1L))
  }

  function() list(
    intercept  = intercept_init,
    alpha_gp   = matrix(0.5, D, Pm1),
    rho_gp     = rep(1.0, D),
    z_gp       = lapply(seq_len(D), \(d) matrix(0, Pm1, M)),
    z_k        = matrix(0, K, Pm1),
    L_Sigma    = sig$L,
    sigma_tau  = sig$scale,
    z_n        = matrix(0, N_active, Pm1),
    L_Omega    = om$L,
    omega_tau  = om$scale,
    Delta_free = Delta_free_init
  )
}

# -------------------------------------------------------
# 5. Fitting functions
# -------------------------------------------------------

fit_mv_linear <- function(
    stan_data,
    stan_file       = here("analysis/sa1/mv_model.stan"),
    init            = NULL,
    chains          = 4L,
    iter_warmup     = 500L,
    iter_sampling   = 1000L,
    adapt_delta     = 0.90,
    max_treedepth   = 10L,
    parallel_chains = 4L,
    seed            = 2741L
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

fit_mv_gp <- function(
    stan_data_gp,
    stan_file       = here("analysis/sa1/mv_model_gp.stan"),
    init            = NULL,
    chains          = 4L,
    iter_warmup     = 500L,
    iter_sampling   = 1000L,
    adapt_delta     = 0.90,
    max_treedepth   = 10L,
    parallel_chains = 4L,
    seed            = 5193L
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
# 6. Extract estimates
# -------------------------------------------------------

extract_mv_estimates <- function(fit, A_raw, V_counts, sa1_ids = NULL) {
  K           <- ncol(A_raw)
  P           <- ncol(V_counts)
  n_k         <- colSums(A_raw)
  party_names <- colnames(V_counts) %||% paste0("Party", seq_len(P))
  sa1_ids     <- sa1_ids %||% colnames(A_raw) %||% paste0("SA1_", seq_len(K))

  # Posterior summaries for Theta_k (K x P) — extract party by party to manage memory
  summ_list <- lapply(seq_len(P), function(p) {
    vars <- paste0("Theta_k[", seq_len(K), ",", p, "]")
    draws <- fit$draws(variables = vars, format = "draws_matrix")
    data.frame(
      sa1   = sa1_ids,
      party = party_names[p],
      n_k   = as.integer(n_k),
      mean  = colMeans(draws),
      sd    = apply(draws, 2, sd),
      lo    = apply(draws, 2, quantile, 0.025),
      hi    = apply(draws, 2, quantile, 0.975)
    )
  })

  summary_df <- bind_rows(summ_list) |>
    as_tibble() |>
    mutate(ci_width = hi - lo)

  # PRAE flat baseline for comparison
  n_j       <- rowSums(A_raw)
  B_mat     <- t(sweep(A_raw, 2, n_k, "/"))
  Y         <- sweep(V_counts, 1, n_j, "/")
  prae_mat  <- B_mat %*% Y
  prae_long <- expand.grid(sa1 = sa1_ids, party = party_names,
                            KEEP.OUT.ATTRS = FALSE) |>
    mutate(prae = as.vector(prae_mat))

  summary_df <- left_join(summary_df, prae_long, by = c("sa1", "party"))

  list(
    summary    = summary_df,
    theta_mean = matrix(summary_df$mean, K, P, dimnames = list(sa1_ids, party_names)),
    theta_lo   = matrix(summary_df$lo,   K, P, dimnames = list(sa1_ids, party_names)),
    theta_hi   = matrix(summary_df$hi,   K, P, dimnames = list(sa1_ids, party_names))
  )
}

# -------------------------------------------------------
# 7. Diagnostics
# -------------------------------------------------------

mv_diagnostics <- function(fit, n_parties = 6L) {
  cat("=== MCMC Diagnostics ===\n")
  diag <- fit$diagnostic_summary(quiet = TRUE)
  cat(sprintf("Divergences:        %d\n", sum(diag$num_divergent)))
  cat(sprintf("Max treedepth hits: %d\n", sum(diag$num_max_treedepth)))
  cat(sprintf("Min E-BFMI:         %.3f\n", min(diag$ebfmi)))

  vars <- c("sigma_tau", "omega_tau", "theta_division")
  cat("\nPosterior summary (sigma_tau, omega_tau, theta_division):\n")
  summ <- fit$summary(variables = vars, .cores = 4L)
  print(summ |> dplyr::select(variable, mean, sd, q5, q95, rhat, ess_bulk) |>
          dplyr::mutate(dplyr::across(where(is.double), \(x) round(x, 3))))
  invisible(summ)
}

# -------------------------------------------------------
# 8. Posterior predictive check
# -------------------------------------------------------

plot_mv_pp_check <- function(fit, stan_data, party_names = NULL,
                              title = "Posterior predictive check") {
  require(ggplot2)

  P  <- stan_data$P
  if (is.null(party_names))
    party_names <- paste0("Party", seq_len(P))

  n_j_vec <- stan_data$n_j
  V_obs   <- stan_data$V   # J x P integer matrix

  # Extract y_rep: draws_matrix, columns indexed as y_rep[j,p]
  yrep_draws <- fit$draws("y_rep", format = "draws_matrix")

  # Posterior mean per (j, p)
  yrep_mean <- matrix(colMeans(yrep_draws), nrow = length(n_j_vec), ncol = P)

  # Build long data frame
  pp_df <- expand.grid(booth = seq_along(n_j_vec), party = party_names,
                        KEEP.OUT.ATTRS = FALSE) |>
    as_tibble() |>
    mutate(
      observed = as.vector(V_obs),
      rep_mean = as.vector(yrep_mean),
      diff     = rep_mean - observed,
      n_j      = n_j_vec[booth],
      obs_share = observed / n_j
    )

  cat(sprintf("y_rep residuals (all parties):\n"))
  cat(sprintf("  Mean diff:  %.2f  SD: %.2f  Max |diff|: %.1f\n",
              mean(pp_df$diff), sd(pp_df$diff), max(abs(pp_df$diff))))

  p1 <- ggplot(pp_df, aes(x = observed, y = rep_mean)) +
    geom_abline(slope = 1, intercept = 0, lty = 2, colour = "grey50") +
    geom_point(aes(size = n_j), alpha = 0.3) +
    scale_size_continuous(range = c(0.4, 2), guide = "none") +
    facet_wrap(~ party, scales = "free") +
    labs(x = "Observed", y = "y_rep mean", title = title) +
    theme_minimal()

  p2 <- ggplot(pp_df, aes(x = obs_share, y = diff)) +
    geom_hline(yintercept = 0, lty = 2, colour = "grey50") +
    geom_point(aes(size = n_j), alpha = 0.3) +
    scale_size_continuous(range = c(0.4, 2), guide = "none") +
    facet_wrap(~ party, scales = "free_x") +
    labs(x = "Observed share", y = "y_rep − observed", title = "Residuals") +
    theme_minimal()

  print(p1); print(p2)
  invisible(pp_df)
}

# -------------------------------------------------------
# 9. Example usage
# -------------------------------------------------------

if (FALSE) {
  #source(here("analysis/sa1/mv_model.R"))

  # ---- Linear model ----------------------------------------
  stan_data_mv <- prepare_mv_stan_data(
    A_raw      = A_raw,
    V_counts   = V_counts,
    X          = Z_with_intercept,
    venue_type = venue_type
  )

  init_mv <- make_mv_stan_init(stan_data_mv, mcem_fit = fit)

  mv_fit <- fit_mv_linear(
    stan_data       = stan_data_mv,
    init            = init_mv,
    chains          = 4L,
    iter_warmup     = 500L,
    iter_sampling   = 1000L,
    adapt_delta     = 0.92,
    parallel_chains = 4L
  )

  mv_diagnostics(mv_fit)
  plot_mv_pp_check(mv_fit, stan_data_mv, party_names = colnames(V_counts),
                   title = "Multivariate linear")

  est_mv <- extract_mv_estimates(mv_fit, A_raw, V_counts)

  # ---- GP model -------------------------------------------
  X_cov <- Z_with_intercept[, -1, drop = FALSE]

  stan_data_mv_gp <- prepare_mv_gp_stan_data(
    A_raw      = A_raw,
    V_counts   = V_counts,
    X_cov      = X_cov,
    venue_type = venue_type,
    M          = 10L,
    L_gp       = 5.0
  )

  init_mv_gp <- make_mv_gp_stan_init(stan_data_mv_gp,
                                      mv_linear_fit = mv_fit,
                                      mcem_fit      = fit)

  mv_gp_fit <- fit_mv_gp(
    stan_data_gp    = stan_data_mv_gp,
    init            = init_mv_gp,
    chains          = 4L,
    iter_warmup     = 500L,
    iter_sampling   = 1000L,
    adapt_delta     = 0.92,
    max_treedepth   = 18L,
    parallel_chains = 4L
  )

  mv_diagnostics(mv_gp_fit)
  plot_mv_pp_check(mv_gp_fit, stan_data_mv_gp, party_names = colnames(V_counts),
                   title = "Multivariate GP")

  est_mv_gp <- extract_mv_estimates(mv_gp_fit, A_raw, V_counts)

  # ---- Compare Teal estimates across models ----------------
  teal_party <- "Teal"
  compare_df <- data.frame(
    linear = est_mv$theta_mean[, teal_party],
    gp     = est_mv_gp$theta_mean[, teal_party],
    mrf    = fit$Theta_k[, which(colnames(V_counts) == teal_party)]
  )
  pairs(compare_df, main = "Teal SA1 estimates: linear vs GP vs MRF")
}
