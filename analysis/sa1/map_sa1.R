# map_sa1.R
#
# Joint MAP optimisation for SA1-level vote share estimation.
#
# Maximises the joint penalised log-likelihood over eta_k (SA1 log-odds),
# eta_jk (cell-level log-odds), and delta_free (venue offsets) with Sigma
# and Omega fixed from a prior MCEM run (empirical Bayes).
#
# Objective:
#   L = sum_j  log Multinomial(y_j | pi_j, n_j)               [Level 3]
#     + sum_n  log N(eta_jk[n] | eta_k[k(n)] + delta_v, Omega) [Level 2]
#     + sum_k  log N(eta_k[k]  | Eta_prior[k], Sigma)          [Level 1]
#
#   where pi_j = sum_{active k} w_jk * softmax([eta_jk[n], 0])
#
# ~62,700 parameters; solved with L-BFGS-B using analytical gradients.
# All gradient operations are fully vectorised via rowsum().
#
# Usage:
#   source(here("analysis/sa1/map_sa1.R"))
#
#   map_data <- prepare_map_data(A_raw, V_counts, fit$Eta_k, venue_type)
#   map_fit  <- fit_map_sa1(
#     map_data  = map_data,
#     Sigma     = fit$sigma,
#     Omega     = fit$omega,
#     Delta_init = fit$Delta   # (P-1) x n_venue_types, column 1 = ordinary ref (zeros)
#   )
#   est <- extract_map_estimates(map_fit, map_data)
#   plot_map_fit_check(map_fit, map_data, party_names = colnames(V_counts))

library(tidyverse)
library(here)

# -------------------------------------------------------
# 1.  Data preparation
# -------------------------------------------------------

prepare_map_data <- function(A_raw, V_counts, Eta_prior, venue_type) {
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
  w_jk     <- A_jk / n_j[active_j]    # fractional allocation weight per active pair

  n_venue_types <- length(unique(venue_type))
  venue_type_n  <- as.integer(venue_type)[active_j]  # venue type for each active pair

  V_int <- matrix(as.integer(V_counts), J, P)

  cat(sprintf(
    "MAP data: J=%d  K=%d  P=%d  N_active=%d  n_params=%d\n",
    J, K, P, nrow(pairs),
    K * PM1 + nrow(pairs) * PM1 + (n_venue_types - 1L) * PM1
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
    venue_type_n  = venue_type_n,
    Eta_prior     = matrix(Eta_prior, K, PM1)
  )
}

# -------------------------------------------------------
# 2.  Parameter packing / unpacking
# -------------------------------------------------------

.pack <- function(eta_k, eta_jk, delta_free) {
  c(as.vector(eta_k), as.vector(eta_jk), as.vector(delta_free))
}

.unpack <- function(params, K, PM1, N_active, n_vt) {
  i1 <- K * PM1
  i2 <- i1 + N_active * PM1
  list(
    eta_k      = matrix(params[seq_len(i1)],              K,       PM1),
    eta_jk     = matrix(params[(i1 + 1L):i2],             N_active, PM1),
    delta_free = matrix(params[(i2 + 1L):length(params)], n_vt - 1L, PM1)
  )
}

# -------------------------------------------------------
# 3.  Objective + gradient (single pass)
# -------------------------------------------------------

map_obj_grad <- function(params, d, Sigma_inv, Omega_inv) {

  up         <- .unpack(params, d$K, d$PM1, d$N_active, d$n_venue_types)
  eta_k      <- up$eta_k        # K       × PM1
  eta_jk     <- up$eta_jk       # N_active × PM1
  delta_free <- up$delta_free   # (n_vt-1) × PM1

  # delta_full: row 1 = 0 (ordinary reference), rows 2..n_vt = free
  delta_full <- rbind(matrix(0, 1L, d$PM1), delta_free)

  # ---- Level 2 residuals ----
  mu_n    <- eta_k[d$active_k, ] + delta_full[d$venue_type_n, ]  # N_active × PM1
  resid_n <- eta_jk - mu_n                                        # N_active × PM1

  # ---- Stable softmax for each active pair ----
  eta_ext  <- cbind(eta_jk, 0)                   # N_active × P  (reference col = 0)
  rmax     <- apply(eta_ext, 1L, max)
  exp_eta  <- exp(eta_ext - rmax)
  s_n      <- exp_eta / rowSums(exp_eta)          # N_active × P

  # ---- Booth-level predicted shares ----
  # pi_j[j, p] = sum_{n: active_j[n]==j} w_jk[n] * s_n[n, p]
  pi_j <- rowsum(d$w_jk * s_n, d$active_j)       # J × P
  pi_j <- pmax(pi_j, 1e-300)

  # ---- Log-likelihood (multinomial) ----
  log_lik <- sum(d$V * log(pi_j))

  # ---- Level 2 log-prior ----
  resid_n_OI <- resid_n %*% Omega_inv             # N_active × PM1  (= OI * resid_n, OI symmetric)
  log_p2     <- -0.5 * sum(resid_n_OI * resid_n)

  # ---- Level 1 log-prior ----
  resid_k    <- eta_k - d$Eta_prior               # K × PM1
  resid_k_SI <- resid_k %*% Sigma_inv             # K × PM1
  log_p1     <- -0.5 * sum(resid_k_SI * resid_k)

  obj <- log_lik + log_p2 + log_p1               # maximise → return -obj

  # ================================================================
  #  GRADIENT
  # ================================================================

  # -- grad eta_jk: multinomial part --
  # For active pair n at booth j:
  #   g_lik[n, q] = w_n * s_n[n, q] * (r_j[q] - C_n)    q = 1..PM1
  #   where r_j = V[j,] / pi_j,  C_n = sum_p s_n[n,p] * r_j[p]
  r_j_mat  <- d$V / pi_j                         # J  × P
  r_jk_mat <- r_j_mat[d$active_j, ]              # N_active × P — gather by booth
  C_n      <- rowSums(s_n * r_jk_mat)            # N_active   — scalar per pair
  # r_jk_mat[,1:PM1] - C_n: R recycles C_n column-wise (N_active vector → rows)
  g_lik_jk <- d$w_jk * s_n[, 1:d$PM1] * (r_jk_mat[, 1:d$PM1] - C_n)  # N_active × PM1

  # -- grad eta_jk: Level 2 part --
  # d log_p2 / d eta_jk[n,] = Omega_inv * resid_n[n,] = resid_n_OI[n,]
  # (d/d eta_jk of -0.5*(eta_jk - mu)' OI (eta_jk - mu) = OI*(eta_jk-mu) = resid_n_OI)
  # Wait: d/d eta_jk of -0.5 * r' * OI * r where r = eta_jk - mu:
  # = -OI * r = -OI * (eta_jk - mu) = -resid_n_OI
  grad_eta_jk <- g_lik_jk - resid_n_OI           # N_active × PM1

  # -- grad eta_k: Level 2 contribution --
  # d log_p2 / d eta_k[k,] = sum_{n: k(n)==k} OI * resid_n[n,]  = rowsum(resid_n_OI)[k,]
  # (d mu_n / d eta_k = I, so grad of -0.5 r'OIr w.r.t. eta_k = +OI * resid_n)
  grad_k_raw <- rowsum(resid_n_OI, d$active_k)   # up to K rows, rownames = group labels
  grad_eta_k_p2 <- matrix(0, d$K, d$PM1)
  grad_eta_k_p2[as.integer(rownames(grad_k_raw)), ] <- grad_k_raw

  # -- grad eta_k: Level 1 contribution --
  grad_eta_k_p1 <- -resid_k_SI                   # K × PM1

  grad_eta_k <- grad_eta_k_p2 + grad_eta_k_p1   # K × PM1

  # -- grad delta_free: Level 2 contribution by venue type --
  # d log_p2 / d delta_free[v-1,] = sum_{n: v_n==v} resid_n_OI[n,]
  grad_dv_raw    <- rowsum(resid_n_OI, d$venue_type_n)
  grad_delta_all <- matrix(0, d$n_venue_types, d$PM1)
  grad_delta_all[as.integer(rownames(grad_dv_raw)), ] <- grad_dv_raw
  grad_delta_free <- grad_delta_all[2:d$n_venue_types, , drop = FALSE]  # drop ordinary row

  grad <- .pack(grad_eta_k, grad_eta_jk, grad_delta_free)

  list(value = -obj, gradient = -grad)
}

# -------------------------------------------------------
# 4.  Main fitting function
# -------------------------------------------------------

fit_map_sa1 <- function(
    map_data,
    Sigma,                # (P-1)×(P-1) SA1-level covariance (from MCEM)
    Omega,                # (P-1)×(P-1) cell-level covariance (from MCEM)
    Delta_init  = NULL,   # (P-1)×n_venue_types; column 1 = ordinary (zeros). NULL → all zeros.
    max_iter    = 1000L,
    factr       = 1e7,    # L-BFGS-B convergence tolerance (1e7 ≈ moderate)
    lmm         = 10L,    # L-BFGS-B memory (number of curvature pairs stored)
    verbose     = TRUE
) {
  d          <- map_data
  Sigma_inv  <- solve((Sigma + t(Sigma)) / 2)
  Omega_inv  <- solve((Omega + t(Omega)) / 2)

  # ---- Initial parameter values ----
  # eta_k: start at MRF prior mean (Level 1 mean)
  eta_k_init <- d$Eta_prior

  # delta: from Delta_init if provided, else zeros
  if (!is.null(Delta_init)) {
    # Delta_init is (P-1) × n_venue_types; rows = parties, cols = venue types
    delta_full_init <- t(Delta_init)            # n_vt × PM1
  } else {
    delta_full_init <- matrix(0, d$n_venue_types, d$PM1)
  }
  delta_free_init <- delta_full_init[2:d$n_venue_types, , drop = FALSE]

  # eta_jk: start at Level 2 mean (zero residuals → s_n consistent with eta_k_init)
  eta_jk_init <- eta_k_init[d$active_k, ] + delta_full_init[d$venue_type_n, ]

  params0 <- .pack(eta_k_init, eta_jk_init, delta_free_init)

  # ---- Caching closure — fn and gr share a single evaluation per parameter point ----
  cache <- new.env(parent = emptyenv())
  cache$par <- NULL
  cache$res <- NULL

  compute <- function(par) {
    if (is.null(cache$par) || !identical(par, cache$par)) {
      cache$res <- map_obj_grad(par, d, Sigma_inv, Omega_inv)
      cache$par <- par
    }
  }

  fn <- function(par) { compute(par); cache$res$value    }
  gr <- function(par) { compute(par); cache$res$gradient }

  # ---- Optimise ----
  if (verbose)
    cat(sprintf("Starting L-BFGS-B: %d parameters  factr=%.0e  lmm=%d\n",
                length(params0), factr, lmm))

  t0  <- proc.time()
  opt <- optim(
    par     = params0,
    fn      = fn,
    gr      = gr,
    method  = "L-BFGS-B",
    control = list(
      maxit   = max_iter,
      factr   = factr,
      lmm     = lmm,
      trace   = as.integer(verbose),
      REPORT  = 50L
    )
  )
  elapsed <- (proc.time() - t0)[["elapsed"]]

  if (verbose) {
    msg <- switch(as.character(opt$convergence),
      "0"  = "converged",
      "1"  = "max iterations reached",
      "52" = "L-BFGS-B error (check parameters)",
      sprintf("code %d", opt$convergence))
    cat(sprintf("Status: %s  |  fn evals: %d  |  -logp: %.4f  |  %.1fs\n",
                msg, opt$counts["function"], opt$value, elapsed))
  }

  list(
    opt     = opt,
    params  = opt$par,
    elapsed = elapsed,
    d       = d         # carry map_data for convenience
  )
}

# -------------------------------------------------------
# 5.  Extract estimates
# -------------------------------------------------------

extract_map_estimates <- function(map_fit, map_data = NULL) {
  d  <- if (!is.null(map_data)) map_data else map_fit$d
  up <- .unpack(map_fit$params, d$K, d$PM1, d$N_active, d$n_venue_types)

  eta_k      <- up$eta_k        # K × PM1
  eta_jk     <- up$eta_jk       # N_active × PM1
  delta_free <- up$delta_free   # (n_vt-1) × PM1

  # SA1-level vote shares: softmax of [eta_k, 0]
  eta_ext <- cbind(eta_k, 0)
  exp_eta <- exp(eta_ext - apply(eta_ext, 1L, max))
  Theta_k <- exp_eta / rowSums(exp_eta)           # K × P

  # Division-level aggregate (weighted by SA1 turnout)
  theta_div <- colSums(Theta_k * d$n_k) / sum(d$n_k)

  # Delta: n_vt × PM1 (row 1 = ordinary ref = 0)
  Delta <- rbind(matrix(0, 1L, d$PM1), delta_free)

  # Implied booth-level predictions
  eta_ext_n <- cbind(eta_jk, 0)
  exp_n     <- exp(eta_ext_n - apply(eta_ext_n, 1L, max))
  s_n       <- exp_n / rowSums(exp_n)
  pi_j_hat  <- rowsum(d$w_jk * s_n, d$active_j)  # J × P

  list(
    Eta_k     = eta_k,           # K × PM1  log-odds
    Theta_k   = Theta_k,         # K × P    vote share simplex
    Delta     = Delta,           # n_vt × PM1 venue offsets
    theta_div = theta_div,       # P-vector  division-level shares
    pi_j_hat  = pi_j_hat,        # J × P    booth-level predictions
    eta_jk    = eta_jk           # N_active × PM1  (for diagnostics)
  )
}

# -------------------------------------------------------
# 6.  Booth-level fit check (deterministic — no posterior draws)
# -------------------------------------------------------

plot_map_fit_check <- function(map_fit, map_data = NULL,
                                party_names = NULL, title = "MAP fit check") {
  require(ggplot2)

  d   <- if (!is.null(map_data)) map_data else map_fit$d
  est <- extract_map_estimates(map_fit, d)

  P <- d$P
  if (is.null(party_names)) party_names <- paste0("Party", seq_len(P))

  obs_df <- tibble(
    booth     = rep(seq_len(d$J), P),
    party     = rep(party_names, each = d$J),
    observed  = as.vector(d$V),
    predicted = as.vector(round(est$pi_j_hat * d$n_j)),
    n_j       = rep(d$n_j, P),
    obs_share = observed / n_j,
    diff      = predicted - observed
  )

  cat(sprintf("Booth-level residuals (counts):\n"))
  cat(sprintf("  Mean: %.2f  SD: %.2f  Max |diff|: %.1f\n",
              mean(obs_df$diff), sd(obs_df$diff), max(abs(obs_df$diff))))

  p1 <- ggplot(obs_df, aes(x = observed, y = predicted)) +
    geom_abline(slope = 1, intercept = 0, lty = 2, colour = "grey50") +
    geom_point(aes(size = n_j), alpha = 0.35) +
    scale_size_continuous(range = c(0.4, 2), guide = "none") +
    facet_wrap(~ party, scales = "free") +
    labs(x = "Observed votes", y = "MAP predicted", title = title) +
    theme_minimal()

  p2 <- ggplot(obs_df, aes(x = obs_share, y = diff)) +
    geom_hline(yintercept = 0, lty = 2, colour = "grey50") +
    geom_point(aes(size = n_j), alpha = 0.35) +
    scale_size_continuous(range = c(0.4, 2), guide = "none") +
    facet_wrap(~ party, scales = "free_x") +
    labs(x = "Observed share", y = "Predicted − Observed", title = "Residuals") +
    theme_minimal()

  print(p1); print(p2)
  invisible(obs_df)
}

# -------------------------------------------------------
# 7.  Gradient check (finite differences — for debugging)
# -------------------------------------------------------

check_map_gradient <- function(map_data, Sigma, Omega,
                                n_check = 20L, eps = 1e-5, seed = 4231L) {
  set.seed(seed)
  d         <- map_data
  Sigma_inv <- solve((Sigma + t(Sigma)) / 2)
  Omega_inv <- solve((Omega + t(Omega)) / 2)

  # Random parameter vector near the prior mean
  K   <- d$K; PM1 <- d$PM1; N <- d$N_active; nv <- d$n_venue_types
  par <- c(as.vector(d$Eta_prior) + rnorm(K * PM1, 0, 0.1),
           rnorm(N * PM1, 0, 0.1),
           rnorm((nv - 1L) * PM1, 0, 0.2))

  res  <- map_obj_grad(par, d, Sigma_inv, Omega_inv)
  grad <- res$gradient

  # Check n_check randomly chosen components
  idx <- sample(length(par), n_check)
  fd  <- numeric(n_check)
  for (i in seq_along(idx)) {
    j      <- idx[i]
    par_p  <- par; par_p[j] <- par_p[j] + eps
    par_m  <- par; par_m[j] <- par_m[j] - eps
    fd[i]  <- (map_obj_grad(par_p, d, Sigma_inv, Omega_inv)$value -
               map_obj_grad(par_m, d, Sigma_inv, Omega_inv)$value) / (2 * eps)
  }

  err <- abs(grad[idx] - fd)
  cat(sprintf("Gradient check (%d components):\n", n_check))
  cat(sprintf("  Max abs error: %.2e  Mean abs error: %.2e\n", max(err), mean(err)))
  invisible(data.frame(analytic = grad[idx], finite_diff = fd, abs_error = err))
}

# -------------------------------------------------------
# 8.  Example usage
# -------------------------------------------------------

if (FALSE) {
  # source(here("analysis/sa1/map_sa1.R"))

  map_data <- prepare_map_data(
    A_raw     = A_raw,
    V_counts  = V_counts,
    Eta_prior = fit$Eta_k,       # K × (P-1) from MCEM run
    venue_type = venue_type
  )

  # Optional: verify gradients before fitting
  check_map_gradient(map_data, Sigma = fit$sigma, Omega = fit$omega)

  # Fit
  map_fit <- fit_map_sa1(
    map_data   = map_data,
    Sigma      = fit$sigma,
    Omega      = fit$omega,
    Delta_init = fit$Delta,    # warm-start venue offsets from MCEM
    max_iter   = 500L,
    factr      = 1e7,
    verbose    = TRUE
  )

  est <- extract_map_estimates(map_fit)
  plot_map_fit_check(map_fit, party_names = colnames(V_counts))

  # Compare to MCEM
  party_names <- colnames(V_counts)
  cat("\nDivision-level estimates:\n")
  print(rbind(
    MAP  = round(est$theta_div,     3),
    MCEM = round(colMeans(fit$Theta_k * map_data$n_k) / sum(map_data$n_k), 3)
  ))
}
