# dem_sa1.R
#
# Deterministic EM (DEM) for SA1-level vote share estimation.
#
# Replaces the stochastic Burnside E-step in MCEM with two closed / analytical
# updates that require no sampler:
#
#   E-step (1) — closed-form η_k update:
#     Treats η_k as the Gaussian posterior mean given current η_{jk}.
#     Only Level 1 and Level 2 priors contribute; the Level 3 multinomial
#     signal is absorbed into η_{jk} by E-step (2).
#
#     η_k*[k] = (Σ⁻¹ + n_k^act · Ω⁻¹)⁻¹ · [Σ⁻¹ g(X_k) + Ω⁻¹ · S_k]
#
#     where S_k = Σ_{n: k(n)=k} (η_{jk}[n] − δ_{v(n)})   and
#           n_k^act = number of active (j,k) pairs at SA1 k
#
#   E-step (2) — booth-parallel η_{jk} MAP:
#     Given fixed η_k, active pairs at different booths are independent.
#     Each booth j is solved independently:
#       max_{η_{jk,j}} log Multinomial(y_j | π_j) + Σ_n log N(η_{jk}[n]|μ_n,Ω)
#     These J=63 small MAP problems run in parallel (parLapply / mclapply).
#
#   M-step (closed form):
#     Δ_v     ← colMeans of (η_{jk} − η_k[k(n)]) over pairs at venue v
#     Ω       ← (1/N) resid_n' resid_n
#     Σ       ← cov.wt(η_k − g(X_k), wt = n_k, method = "ML")$cov
#     g(X_k)  ← MRF re-fit on current η_k [optional, update_mrf = TRUE]
#
# Trade-off vs MCEM:
#   - Loses hard booth-margin (Burnside) constraint; uses soft w_{jk} weights
#   - Gains: no sampler, no convergence monitoring, no socket cluster for E-step
#   - η_k update is a matrix solve per SA1, not a stochastic draw
#
# Usage:
#   source(here("analysis/sa1/dem_sa1.R"))
#
#   dem_data <- prepare_dem_data(A_raw, V_counts, fit$Eta_k, venue_type)
#   dem_fit  <- dem_sa1(
#     dem_data   = dem_data,
#     Z          = Z_with_intercept,
#     Sigma_init = fit$sigma,
#     Omega_init = fit$omega,
#     Delta_init = fit$Delta    # (P-1) × n_venue_types; col 1 = ordinary (zeros)
#   )
#   est <- extract_dem_estimates(dem_fit)
#   plot_dem_fit_check(dem_fit, party_names = colnames(V_counts))

library(tidyverse)
library(here)

# -------------------------------------------------------
# 1.  Data preparation
# -------------------------------------------------------

prepare_dem_data <- function(A_raw, V_counts, Eta_prior, venue_type) {
  J   <- nrow(A_raw)
  K   <- ncol(A_raw)
  P   <- ncol(V_counts)
  PM1 <- P - 1L

  pairs    <- which(A_raw > 0, arr.ind = TRUE)
  active_j <- as.integer(pairs[, 1])
  active_k <- as.integer(pairs[, 2])
  A_jk     <- A_raw[pairs]
  n_j      <- as.integer(rowSums(A_raw))
  n_k      <- as.integer(colSums(A_raw))
  w_jk     <- A_jk / n_j[active_j]
  n_k_act  <- tabulate(active_k, nbins = K)   # active pairs per SA1

  n_venue_types <- length(unique(venue_type))
  venue_type_n  <- as.integer(venue_type)[active_j]

  V_int <- matrix(as.integer(V_counts), J, P)

  # Per-booth data structures (precomputed for parallel dispatch)
  booth_list <- lapply(seq_len(J), function(j) {
    idx <- which(active_j == j)
    list(
      j            = j,
      idx          = idx,              # positions into the N_active arrays
      active_k_j   = active_k[idx],
      w_j          = w_jk[idx],
      y_j          = V_int[j, ],
      venue_type_j = venue_type_n[idx]
    )
  })

  cat(sprintf(
    "DEM data: J=%d  K=%d  P=%d  N_active=%d  n_k_act range=[%d,%d]\n",
    J, K, P, nrow(pairs), min(n_k_act), max(n_k_act)
  ))

  list(
    J             = J,
    K             = K,
    P             = P,
    PM1           = PM1,
    N_active      = nrow(pairs),
    n_venue_types = n_venue_types,
    active_j      = active_j,
    active_k      = active_k,
    w_jk          = w_jk,
    V             = V_int,
    n_j           = n_j,
    n_k           = n_k,
    n_k_act       = n_k_act,
    venue_type_n  = venue_type_n,
    Eta_prior     = matrix(Eta_prior, K, PM1),
    booth_list    = booth_list
  )
}

# -------------------------------------------------------
# 2.  E-step (1): closed-form η_k update
# -------------------------------------------------------
# Posterior mean of η_k given η_{jk}, Δ, Ω, Σ, g(X_k).
# Objective is jointly concave, so this is the unique maximum.

.update_eta_k <- function(eta_jk, d, delta_full, Sigma_inv, Omega_inv, Eta_hat) {
  PM1 <- d$PM1

  # Adjusted cell log-odds: remove venue offset before averaging up to SA1
  adj_n  <- eta_jk - delta_full[d$venue_type_n, ]   # N_active × PM1

  # S_k: sum of adjusted cell log-odds per SA1  (K × PM1)
  S_k_raw  <- rowsum(adj_n, d$active_k)
  S_k      <- matrix(0, d$K, PM1)
  S_k[as.integer(rownames(S_k_raw)), ] <- S_k_raw

  # RHS = Sigma_inv %*% g(X_k) + Omega_inv %*% S_k  (K × PM1)
  RHS <- Eta_hat %*% Sigma_inv + S_k %*% Omega_inv  # K × PM1 (right-multiplied, symmetric)

  # LHS precision matrix varies by n_k_act; group to avoid repeated solves
  eta_k_new <- matrix(0, d$K, PM1)
  for (n_act in unique(d$n_k_act)) {
    P_inv    <- solve(Sigma_inv + n_act * Omega_inv)  # PM1 × PM1
    idx_k    <- which(d$n_k_act == n_act)
    # η_k*[k,] = RHS[k,] %*% P_inv  (row vector × PM1 × PM1)
    eta_k_new[idx_k, ] <- RHS[idx_k, , drop = FALSE] %*% P_inv
  }
  eta_k_new
}

# -------------------------------------------------------
# 3.  E-step (2): per-booth MAP objective + gradient
# -------------------------------------------------------

.booth_obj_grad <- function(par, bdata, eta_k, delta_full, Omega_inv, PM1, P) {
  N_j      <- length(bdata$w_j)
  eta_jk_j <- matrix(par, N_j, PM1)

  mu_n    <- eta_k[bdata$active_k_j, , drop = FALSE] +
             delta_full[bdata$venue_type_j, , drop = FALSE]
  resid_n <- eta_jk_j - mu_n

  # Stable softmax
  eta_ext <- cbind(eta_jk_j, 0)
  rmax    <- apply(eta_ext, 1L, max)
  exp_e   <- exp(eta_ext - rmax)
  s_n     <- exp_e / rowSums(exp_e)         # N_j × P

  # Booth-level predicted shares
  pi_j <- colSums(bdata$w_j * s_n)          # P-vector
  pi_j <- pmax(pi_j, 1e-300)

  # Objective
  log_lik <- sum(bdata$y_j * log(pi_j))
  resid_OI <- resid_n %*% Omega_inv
  log_p2   <- -0.5 * sum(resid_OI * resid_n)
  obj      <- log_lik + log_p2

  # Gradient
  r_j   <- bdata$y_j / pi_j                 # P-vector
  C_n   <- as.vector(s_n %*% r_j)           # N_j
  # Broadcast r_j[1:PM1] across rows (one row per active pair)
  r_mat <- matrix(r_j[seq_len(PM1)], N_j, PM1, byrow = TRUE)
  g_lik <- bdata$w_j * s_n[, seq_len(PM1), drop = FALSE] * (r_mat - C_n)
  grad  <- as.vector(g_lik - resid_OI)

  list(value = -obj, gradient = -grad)
}

# Run MAP for a single booth; returns updated η_{jk} rows for that booth
.booth_map <- function(bdata, eta_k, delta_full, Omega_inv, PM1, P,
                       eta_jk_init, factr = 1e7) {
  N_j    <- length(bdata$w_j)
  params <- as.vector(eta_jk_init[bdata$idx, , drop = FALSE])

  cache <- new.env(parent = emptyenv())
  cache$par <- NULL; cache$res <- NULL
  compute <- function(p) {
    if (is.null(cache$par) || !identical(p, cache$par)) {
      cache$res <- .booth_obj_grad(p, bdata, eta_k, delta_full, Omega_inv, PM1, P)
      cache$par <- p
    }
  }

  opt <- optim(
    par     = params,
    fn      = function(p) { compute(p); cache$res$value    },
    gr      = function(p) { compute(p); cache$res$gradient },
    method  = "L-BFGS-B",
    control = list(maxit = 300L, factr = factr, lmm = 5L, trace = 0L)
  )
  list(idx = bdata$idx, eta = matrix(opt$par, N_j, PM1))
}

# Run all booth MAPs, optionally in parallel
.run_booth_maps <- function(d, eta_k, delta_full, Omega_inv, eta_jk_cur,
                             factr = 1e7, cl = NULL) {
  args <- list(
    eta_k      = eta_k,
    delta_full = delta_full,
    Omega_inv  = Omega_inv,
    PM1        = d$PM1,
    P          = d$P,
    eta_jk_init = eta_jk_cur,
    factr       = factr
  )

  run_one <- function(bdata) {
    do.call(.booth_map, c(list(bdata = bdata), args))
  }

  results <- if (!is.null(cl)) {
    # Export required objects to socket workers
    parallel::clusterExport(cl, c(".booth_map", ".booth_obj_grad"), envir = environment())
    parallel::clusterExport(cl, names(args), envir = list2env(args))
    parallel::parLapply(cl, d$booth_list, run_one)
  } else {
    lapply(d$booth_list, run_one)
  }

  # Scatter results back into the N_active × PM1 matrix
  eta_jk_new <- eta_jk_cur
  for (res in results) eta_jk_new[res$idx, ] <- res$eta
  eta_jk_new
}

# -------------------------------------------------------
# 4.  M-step: closed-form updates for Δ, Σ, Ω
# -------------------------------------------------------

.mstep <- function(eta_k, eta_jk, d, Eta_hat,
                   update_mrf = FALSE, Z = NULL, rf_params = NULL, rf_cl = NULL) {

  PM1 <- d$PM1

  # -- Δ: column means of (η_{jk} − η_k[k(n)]) per venue type --
  raw_resid <- eta_jk - eta_k[d$active_k, ]   # N_active × PM1 (removes SA1 mean)
  dv_raw    <- rowsum(raw_resid, d$venue_type_n)
  n_vt_obs  <- tabulate(d$venue_type_n, nbins = d$n_venue_types)
  # delta[v, ] = colSums(raw_resid for venue v) / n_pairs_at_v
  delta_full_new <- matrix(0, d$n_venue_types, PM1)
  for (v in seq_len(d$n_venue_types)) {
    if (n_vt_obs[v] > 0) {
      vrow <- which(as.integer(rownames(dv_raw)) == v)
      if (length(vrow))
        delta_full_new[v, ] <- dv_raw[vrow, ] / n_vt_obs[v]
    }
  }
  # Anchor ordinary (venue type 1) at zero; absorb its mean into an intercept
  delta_full_new <- delta_full_new - matrix(delta_full_new[1, ], d$n_venue_types, PM1, byrow = TRUE)

  # -- Ω: MLE covariance of cell residuals (zero-mean assumption) --
  resid_n  <- eta_jk - eta_k[d$active_k, ] -
              delta_full_new[d$venue_type_n, ]       # N_active × PM1
  Omega_new <- crossprod(resid_n) / d$N_active
  Omega_new <- (Omega_new + t(Omega_new)) / 2        # symmetrise

  # -- Σ: population-weighted MLE covariance of Level 1 residuals --
  resid_k   <- eta_k - Eta_hat                        # K × PM1
  Sigma_new <- cov.wt(resid_k, wt = d$n_k, method = "ML")$cov
  Sigma_new <- (Sigma_new + t(Sigma_new)) / 2

  # -- Optional: re-fit MRF on current η_k to update g(X_k) --
  Eta_hat_new <- Eta_hat
  if (update_mrf) {
    if (is.null(Z)) stop("Z (covariate matrix) required when update_mrf = TRUE")
    source(here("analysis/sa1/mcem/fit_rf_mstep.R"), local = TRUE)
    X_cov   <- if (ncol(Z) > d$K) Z[, -1] else Z     # drop intercept if present
    rf_out  <- fit_rf_mstep(
      logodds    = eta_k,
      X          = X_cov,
      wt         = d$n_k,
      cl         = rf_cl,
      mtry_vals      = rf_params$mtry_vals     %||% 2L,
      nodesize_vals  = rf_params$nodesize_vals %||% 20L,
      nsplit_vals    = rf_params$nsplit_vals   %||% 0L,
      ntree          = rf_params$ntree         %||% 500L,
      verbose        = FALSE
    )
    Eta_hat_new <- rf_out$eta_hat
  }

  list(
    delta_full = delta_full_new,
    Omega      = Omega_new,
    Sigma      = Sigma_new,
    Eta_hat    = Eta_hat_new
  )
}

# Small pipe-free null-coalescing helper
`%||%` <- function(a, b) if (!is.null(a)) a else b

# -------------------------------------------------------
# 5.  Complete-data log-likelihood (for monitoring)
# -------------------------------------------------------

.complete_log_lik <- function(eta_k, eta_jk, d, delta_full,
                               Sigma_inv, Omega_inv, Eta_hat) {
  # Level 3
  mu_n    <- eta_k[d$active_k, ] + delta_full[d$venue_type_n, ]
  eta_ext <- cbind(eta_jk, 0)
  rmax    <- apply(eta_ext, 1L, max)
  exp_e   <- exp(eta_ext - rmax)
  s_n     <- exp_e / rowSums(exp_e)
  pi_j    <- pmax(rowsum(d$w_jk * s_n, d$active_j), 1e-300)
  ll3     <- sum(d$V * log(pi_j))

  # Level 2
  resid_n <- eta_jk - mu_n
  ll2     <- -0.5 * sum((resid_n %*% Omega_inv) * resid_n)

  # Level 1
  resid_k <- eta_k - Eta_hat
  ll1     <- -0.5 * sum((resid_k %*% Sigma_inv) * resid_k)

  ll3 + ll2 + ll1
}

# -------------------------------------------------------
# 6.  Main DEM loop
# -------------------------------------------------------

dem_sa1 <- function(
    dem_data,
    Z              = NULL,      # K × Q covariate matrix (needed if update_mrf = TRUE)
    Sigma_init,                  # (P-1)×(P-1) SA1-level covariance
    Omega_init,                  # (P-1)×(P-1) cell-level covariance
    Delta_init     = NULL,       # (P-1)×n_vt; col 1 = ordinary ref. NULL → zeros.
    max_iter       = 100L,
    tol            = 1e-4,       # convergence on relative Frobenius change in (Σ,Ω,Δ)
    inner_factr    = 1e7,        # L-BFGS-B tolerance for per-booth MAP
    update_mrf     = FALSE,
    rf_params      = NULL,
    rf_cl          = NULL,       # socket cluster for MRF re-fit
    booth_cl       = NULL,       # socket cluster for booth-parallel MAP
    verbose        = TRUE
) {
  d <- dem_data

  # ---- Initialise ----
  Sigma     <- (Sigma_init + t(Sigma_init)) / 2
  Omega     <- (Omega_init + t(Omega_init)) / 2
  Sigma_inv <- solve(Sigma)
  Omega_inv <- solve(Omega)

  if (!is.null(Delta_init)) {
    delta_full <- t(Delta_init)           # n_vt × PM1
  } else {
    delta_full <- matrix(0, d$n_venue_types, d$PM1)
  }

  Eta_hat <- d$Eta_prior                  # K × PM1; updated if update_mrf = TRUE

  # Initialise η_k and η_{jk} from prior means (zero residuals at both levels)
  eta_k   <- Eta_hat
  eta_jk  <- eta_k[d$active_k, ] + delta_full[d$venue_type_n, ]

  history <- vector("list", max_iter)
  if (verbose) cat(sprintf(
    "DEM: %d EM iterations  (J=%d booths, K=%d SA1s, N=%d active pairs)\n",
    max_iter, d$J, d$K, d$N_active
  ))

  for (iter in seq_len(max_iter)) {

    Sigma_old <- Sigma; Omega_old <- Omega; delta_old <- delta_full

    # ---- E-step (1): closed-form η_k update ----
    eta_k  <- .update_eta_k(eta_jk, d, delta_full, Sigma_inv, Omega_inv, Eta_hat)

    # ---- E-step (2): booth-parallel η_{jk} MAP ----
    eta_jk <- .run_booth_maps(d, eta_k, delta_full, Omega_inv, eta_jk,
                               factr = inner_factr, cl = booth_cl)

    # ---- M-step ----
    ms <- .mstep(eta_k, eta_jk, d, Eta_hat,
                 update_mrf = update_mrf, Z = Z,
                 rf_params = rf_params, rf_cl = rf_cl)

    delta_full <- ms$delta_full
    Omega      <- ms$Omega;      Omega_inv <- solve(Omega)
    Sigma      <- ms$Sigma;      Sigma_inv <- solve(Sigma)
    Eta_hat    <- ms$Eta_hat

    # ---- Convergence diagnostics ----
    ll <- .complete_log_lik(eta_k, eta_jk, d, delta_full, Sigma_inv, Omega_inv, Eta_hat)

    d_Sigma <- norm(Sigma - Sigma_old, "F") / (norm(Sigma_old, "F") + 1e-10)
    d_Omega <- norm(Omega - Omega_old, "F") / (norm(Omega_old, "F") + 1e-10)
    d_delta <- norm(delta_full - delta_old, "F") / (norm(delta_old, "F") + 1e-10)
    converged <- max(d_Sigma, d_Omega, d_delta) < tol

    history[[iter]] <- list(
      iter = iter, ll = ll,
      d_Sigma = d_Sigma, d_Omega = d_Omega, d_delta = d_delta
    )

    if (verbose)
      cat(sprintf(
        "  iter %3d  loglik=%10.2f  dΣ=%.2e  dΩ=%.2e  dΔ=%.2e%s\n",
        iter, ll, d_Sigma, d_Omega, d_delta,
        if (converged) "  [converged]" else ""
      ))

    if (converged) { history <- history[seq_len(iter)]; break }
  }

  list(
    eta_k      = eta_k,
    eta_jk     = eta_jk,
    Eta_hat    = Eta_hat,
    Sigma      = Sigma,
    Omega      = Omega,
    Delta      = t(delta_full),   # (P-1) × n_vt, matching fit$Delta layout
    history    = history,
    dem_data   = d
  )
}

# -------------------------------------------------------
# 7.  Extract estimates
# -------------------------------------------------------

extract_dem_estimates <- function(dem_fit) {
  d       <- dem_fit$dem_data
  eta_k   <- dem_fit$eta_k
  eta_jk  <- dem_fit$eta_jk

  # SA1-level vote shares
  eta_ext <- cbind(eta_k, 0)
  exp_e   <- exp(eta_ext - apply(eta_ext, 1L, max))
  Theta_k <- exp_e / rowSums(exp_e)                    # K × P

  # Division-level aggregate
  theta_div <- colSums(Theta_k * d$n_k) / sum(d$n_k)

  # Booth-level predicted shares
  # dem_fit$Delta is (P-1) × n_vt, stored as t(delta_full) — recover delta_full
  delta_full <- t(dem_fit$Delta)   # n_vt × PM1

  eta_ext_n <- cbind(eta_jk, 0)
  exp_n     <- exp(eta_ext_n - apply(eta_ext_n, 1L, max))
  s_n       <- exp_n / rowSums(exp_n)
  pi_j_hat  <- rowsum(d$w_jk * s_n, d$active_j)       # J × P

  list(
    Eta_k     = eta_k,
    Theta_k   = Theta_k,
    Delta     = dem_fit$Delta,
    Sigma     = dem_fit$Sigma,
    Omega     = dem_fit$Omega,
    theta_div = theta_div,
    pi_j_hat  = pi_j_hat
  )
}

# -------------------------------------------------------
# 8.  Booth-level fit check
# -------------------------------------------------------

plot_dem_fit_check <- function(dem_fit, party_names = NULL,
                                title = "DEM fit check") {
  require(ggplot2)
  d   <- dem_fit$dem_data
  est <- extract_dem_estimates(dem_fit)
  P   <- d$P

  if (is.null(party_names)) party_names <- paste0("Party", seq_len(P))

  fit_df <- tibble(
    booth     = rep(seq_len(d$J), P),
    party     = rep(party_names, each = d$J),
    observed  = as.vector(d$V),
    predicted = as.vector(round(est$pi_j_hat * d$n_j)),
    n_j       = rep(d$n_j, P),
    obs_share = observed / n_j,
    diff      = predicted - observed
  )

  cat(sprintf("Booth residuals: mean=%.2f  SD=%.2f  max|diff|=%.1f\n",
              mean(fit_df$diff), sd(fit_df$diff), max(abs(fit_df$diff))))

  p1 <- ggplot(fit_df, aes(x = observed, y = predicted)) +
    geom_abline(slope = 1, intercept = 0, lty = 2, colour = "grey50") +
    geom_point(aes(size = n_j), alpha = 0.35) +
    scale_size_continuous(range = c(0.4, 2), guide = "none") +
    facet_wrap(~ party, scales = "free") +
    labs(x = "Observed", y = "DEM predicted", title = title) +
    theme_minimal()

  p2 <- ggplot(fit_df, aes(x = obs_share, y = diff)) +
    geom_hline(yintercept = 0, lty = 2, colour = "grey50") +
    geom_point(aes(size = n_j), alpha = 0.35) +
    scale_size_continuous(range = c(0.4, 2), guide = "none") +
    facet_wrap(~ party, scales = "free_x") +
    labs(x = "Observed share", y = "Predicted − Observed", title = "Residuals") +
    theme_minimal()

  print(p1); print(p2)
  invisible(fit_df)
}

# -------------------------------------------------------
# 9.  Convergence history plot
# -------------------------------------------------------

plot_dem_history <- function(dem_fit) {
  require(ggplot2)
  hist_df <- bind_rows(lapply(dem_fit$history, as_tibble))

  p1 <- ggplot(hist_df, aes(iter, ll)) +
    geom_line() + geom_point(size = 1) +
    labs(x = "EM iteration", y = "Complete-data log-likelihood") +
    theme_minimal()

  p2 <- hist_df |>
    select(iter, dΣ = d_Sigma, dΩ = d_Omega, dΔ = d_delta) |>
    pivot_longer(-iter, names_to = "param", values_to = "rel_change") |>
    ggplot(aes(iter, rel_change, colour = param)) +
    geom_line() +
    scale_y_log10() +
    labs(x = "EM iteration", y = "Relative change (log scale)", colour = NULL) +
    theme_minimal()

  print(p1); print(p2)
  invisible(hist_df)
}

# -------------------------------------------------------
# 10.  Example usage
# -------------------------------------------------------

if (TRUE) {
  # source(here("analysis/sa1/dem_sa1.R"))

  load(here("data/t_wentworth_mat_adjusted.RData"), verbose = TRUE)
  n_k <- colSums(A_raw)

  ## load MRF-MCEM fit
  load(here("analysis/sa1/mcem/mcem_fit.RData"))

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
  pp_venue_type <- classify_venue(rownames(A_raw))
  venue_type <- venue_map[tolower(pp_venue_type)]  # integer codes
  venue_type <- venue_map[classify_venue(rownames(A_raw))]
  venue_type <- venue_map[tolower(pp_venue_type)]  # integer codes

  dem_data <- prepare_dem_data(
    A_raw      = A_raw,
    V_counts   = V_counts,
    Eta_prior  = fit$Eta_k,        # warm-start from MCEM
    venue_type = venue_type
  )

  # -- Basic run (fixed MRF, no parallelism) --
  dem_fit <- dem_sa1(
    dem_data   = dem_data,
    Sigma_init = fit$sigma,
    Omega_init = fit$omega,
    Delta_init = fit$Delta,
    max_iter   = 50L,
    tol        = 1e-4,
    verbose    = TRUE
  )

  plot_dem_history(dem_fit)
  est <- extract_dem_estimates(dem_fit)
  plot_dem_fit_check(dem_fit, party_names = colnames(V_counts))

  # Compare division-level estimates to MCEM
  cat("\nDivision-level estimates:\n")
  print(rbind(
    DEM  = round(est$theta_div, 3),
    MCEM = round(colMeans(fit$Theta_k * dem_data$n_k) / sum(dem_data$n_k), 3)
  ))

  # -- With MRF update and socket cluster for booth MAP --
  # booth_cl <- parallel::makeCluster(8L)
  # dem_fit_mrf <- dem_sa1(
  #   dem_data   = dem_data,
  #   Z          = Z_with_intercept,
  #   Sigma_init = fit$sigma,
  #   Omega_init = fit$omega,
  #   Delta_init = fit$Delta,
  #   max_iter   = 50L,
  #   update_mrf = TRUE,
  #   rf_params  = list(mtry_vals=2L, nodesize_vals=20L, nsplit_vals=0L, ntree=500L),
  #   rf_cl      = cl_rf,
  #   booth_cl   = booth_cl,
  #   verbose    = TRUE
  # )
  # parallel::stopCluster(booth_cl)
}
