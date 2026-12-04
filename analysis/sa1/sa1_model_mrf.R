# sa1_model_mrf.R
#
# Fit sa1_model_mrf.stan: SA1-level vote share model with MRF empirical
# Bayes prior, sparse allocation matrix, and direct multinomial likelihood.
#
# Typical usage:
#
#   source(here("analysis/sa1/sa1_model_mrf.R"))
#   stan_data <- prepare_mrf_stan_data(A_raw, V_counts, fit, venue_type)
#   init_fn   <- make_mrf_stan_init(fit, stan_data)
#   mrf_fit   <- fit_mrf_model(stan_data, init = init_fn)
#   est       <- extract_mrf_estimates(mrf_fit, A_raw, V_counts)

library(cmdstanr)
library(posterior)
library(here)
library(tidyverse)

# -------------------------------------------------------
# 1. Prepare Stan data
# -------------------------------------------------------

prepare_mrf_stan_data <- function(
    A_raw,
    V_counts,
    mcem_fit,          # output of mcem_sa1() — supplies Eta_prior and n_k
    venue_type,        # integer vector length J (1 = ordinary reference)
    sigma_Sigma = 1.0, # half-normal prior scale for SA1 residual SDs
    sigma_delta = 0.5  # normal prior scale for venue offsets
) {
  J <- nrow(A_raw); K <- ncol(A_raw); P <- ncol(V_counts)
  n_j <- as.integer(rowSums(A_raw))
  n_k <- as.integer(colSums(A_raw))

  # Sparse active pairs: only (j,k) where A_raw[j,k] > 0
  pairs    <- which(A_raw > 0, arr.ind = TRUE)
  active_j <- as.integer(pairs[, 1])
  active_k <- as.integer(pairs[, 2])
  A_jk     <- A_raw[pairs]
  N_active <- nrow(pairs)

  cat(sprintf("Sparse A_raw: %d active (j,k) pairs of %d total (%.1f%% dense)\n",
              N_active, J * K, 100 * N_active / (J * K)))

  # MRF prior mean: Eta_k from MCEM (K x P-1)
  Eta_prior <- mcem_fit$Eta_k

  n_venue_types <- length(unique(venue_type))

  list(
    J             = J,
    K             = K,
    P             = P,
    N_active      = N_active,
    n_venue_types = n_venue_types,
    active_j      = active_j,
    active_k      = active_k,
    A_jk          = A_jk,
    n_j           = n_j,
    V             = V_counts,
    venue_type    = as.integer(venue_type),
    n_k           = n_k,
    Eta_prior     = Eta_prior,
    sigma_Sigma   = sigma_Sigma,
    sigma_delta   = sigma_delta
  )
}

# -------------------------------------------------------
# 2. Warm-start initial values from MCEM fit
# -------------------------------------------------------

make_mrf_stan_init <- function(mcem_fit, stan_data) {
  # Decompose MCEM sigma ((P-1)x(P-1) covariance) into Cholesky components
  P    <- stan_data$P
  Pm1  <- P - 1L
  sig  <- mcem_fit$sigma

  # Ensure positive definiteness (add small jitter if needed)
  sig  <- (sig + t(sig)) / 2
  sig  <- sig + diag(1e-6, Pm1)

  sigma_tau_init <- sqrt(pmax(diag(sig), 1e-4))
  D_inv          <- diag(1 / sigma_tau_init)
  corr           <- D_inv %*% sig %*% D_inv
  corr           <- (corr + t(corr)) / 2
  diag(corr)     <- 1.0
  L_Sigma_init   <- t(chol(corr))   # lower triangular Cholesky of correlation

  # z_k = 0 starts Eta_k exactly at Eta_prior (= MCEM fit$Eta_k)
  z_k_init <- matrix(0.0, stan_data$K, Pm1)

  # Venue offsets: columns 2..n_venue_types (ordinary = reference = col 1)
  nv <- stan_data$n_venue_types
  Delta_free_init <- if (nv > 1L)
    mcem_fit$Delta[, 2:nv, drop = FALSE]
  else
    matrix(0.0, Pm1, 0L)

  function() list(
    z_k        = z_k_init,
    L_Sigma    = L_Sigma_init,
    sigma_tau  = sigma_tau_init,
    Delta_free = Delta_free_init
  )
}

# -------------------------------------------------------
# 3. Fit the model
# -------------------------------------------------------

fit_mrf_model <- function(
    stan_data,
    stan_file       = here("analysis/sa1/sa1_model_mrf.stan"),
    init            = NULL,
    chains          = 4L,
    iter_warmup     = 500L,
    iter_sampling   = 1000L,
    adapt_delta     = 0.90,
    max_treedepth   = 10L,
    parallel_chains = 4L,
    seed            = 8341L,
    show_exceptions = FALSE
) {
  cat(sprintf(
    "\nFitting MRF Stan model: J=%d K=%d P=%d N_active=%d\n",
    stan_data$J, stan_data$K, stan_data$P, stan_data$N_active
  ))
  cat(sprintf(
    "Free parameters: %d z_k  +  %d Cholesky  +  %d sigma_tau  +  %d Delta\n",
    stan_data$K * (stan_data$P - 1L),
    (stan_data$P - 1L) * stan_data$P / 2L,
    stan_data$P - 1L,
    (stan_data$P - 1L) * max(0L, stan_data$n_venue_types - 1L)
  ))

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
    show_exceptions  = show_exceptions,
    refresh          = 100L
  )
}

# -------------------------------------------------------
# 4. Extract SA1-level estimates
# -------------------------------------------------------

extract_mrf_estimates <- function(
    fit,
    A_raw,
    V_counts,
    party_names = NULL,
    sa1_ids     = NULL
) {
  K <- ncol(A_raw); P <- ncol(V_counts)

  if (is.null(party_names)) party_names <- colnames(V_counts) %||% paste0("Party", seq_len(P))
  if (is.null(sa1_ids))     sa1_ids     <- colnames(A_raw)    %||% paste0("SA1_",  seq_len(K))

  # ---- Theta_k draws: S x K x P --------------------------------
  draws_df <- fit$draws(variables = "Theta_k", format = "draws_df")
  S        <- nrow(draws_df)
  Theta_k  <- array(NA_real_, c(S, K, P),
                    dimnames = list(NULL, sa1_ids, party_names))
  for (k in seq_len(K))
    for (p in seq_len(P)) {
      nm <- sprintf("Theta_k[%d,%d]", k, p)
      if (nm %in% names(draws_df)) Theta_k[, k, p] <- draws_df[[nm]]
    }

  # ---- Posterior summaries -------------------------------------
  theta_mean <- apply(Theta_k, c(2, 3), mean)
  theta_sd   <- apply(Theta_k, c(2, 3), sd)
  theta_lo   <- apply(Theta_k, c(2, 3), quantile, 0.025)
  theta_hi   <- apply(Theta_k, c(2, 3), quantile, 0.975)

  # ---- PRAE flat baseline for comparison -----------------------
  n_j        <- rowSums(A_raw)
  n_k        <- colSums(A_raw)
  B_mat      <- t(sweep(A_raw, 2, n_k, "/"))
  Y          <- sweep(V_counts, 1, n_j, "/")
  Theta_prae <- B_mat %*% Y

  # ---- Long-format summary -------------------------------------
  summary_df <- expand.grid(sa1 = sa1_ids, party = party_names,
                             KEEP.OUT.ATTRS = FALSE) |>
    as_tibble() |>
    mutate(
      n_k      = n_k[match(sa1, sa1_ids)],
      mean     = as.vector(theta_mean),
      sd       = as.vector(theta_sd),
      lo       = as.vector(theta_lo),
      hi       = as.vector(theta_hi),
      ci_width = hi - lo,
      prae     = as.vector(Theta_prae)
    )

  list(
    draws      = Theta_k,
    summary    = summary_df,
    theta_mean = theta_mean,
    theta_lo   = theta_lo,
    theta_hi   = theta_hi
  )
}

# -------------------------------------------------------
# 5. Diagnostics
# -------------------------------------------------------

mrf_diagnostics <- function(fit) {
  cat("=== MCMC Diagnostics ===\n")
  diag <- fit$diagnostic_summary(quiet = TRUE)
  cat(sprintf("Divergences:        %d\n", sum(diag$num_divergent)))
  cat(sprintf("Max treedepth hits: %d\n", sum(diag$num_max_treedepth)))
  cat(sprintf("Min E-BFMI:         %.3f\n", min(diag$ebfmi)))

  summ <- fit$summary(
    variables = c("sigma_tau", "Delta_free", "theta_division"),
    .cores    = 4L
  )
  cat("\nPosterior summary (sigma_tau, Delta_free, theta_division):\n")
  print(summ, digits = 3)
  invisible(summ)
}

# -------------------------------------------------------
# 6. Example usage
# -------------------------------------------------------

if (FALSE) {
  source(here("analysis/sa1/mcem/mcem_sa1.R"))

  stan_data <- prepare_mrf_stan_data(
    A_raw      = A_raw,
    V_counts   = V_counts,
    mcem_fit   = fit,
    venue_type = venue_type
  )

  init_fn <- make_mrf_stan_init(fit, stan_data)

  mrf_fit <- fit_mrf_model(
    stan_data       = stan_data,
    init            = init_fn,
    chains          = 4L,
    iter_warmup     = 500L,
    iter_sampling   = 1000L,
    adapt_delta     = 0.92,
    parallel_chains = 4L
  )

  mrf_diagnostics(mrf_fit)

  est <- extract_mrf_estimates(mrf_fit, A_raw, V_counts)

  # SA1 credible intervals for Teal
  est$summary |>
    filter(party == "Teal") |>
    arrange(desc(mean)) |>
    select(sa1, n_k, mean, lo, hi, ci_width, prae)
}
