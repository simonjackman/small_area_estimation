# saem_sa1.R
#
# Stochastic Approximation EM (SAEM) for SA1-level vote share estimation.
# Reuses all infrastructure from mcem_sa1.R (E-step, model, data, socket cluster).
#
# Compared to MCEM, SAEM replaces independent E-steps with a running weighted
# average of sufficient statistics:
#
#   S_t = (1 - alpha_t) * S_{t-1} + alpha_t * S_t^{MC}
#
# where alpha_t = 1 during a burn-in phase (equivalent to MCEM) and then
# alpha_t = (t - n_burnin)^{-gamma} for gamma in (0.5, 1).  This damps the MC
# noise without requiring large M, allowing convergence with M = 5-20 draws per
# iteration rather than M = 500-2000.
#
# References: Delyon, Lavielle & Moulines (1999); Kuhn & Lavielle (2004).
#
# Sufficient statistics accumulated:
#   S_y      K x P        expected SA1-level vote counts
#   S_delta  (P-1) x V    mean cell log-odds deviation from eta_k, by venue
#   S_omega2 scalar       pooled mean squared residual after removing delta_v

# -------------------------------------------------------
# Source shared infrastructure from mcem_sa1.R
# (loads data, .so, helper functions, venue_type, etc.)
# -------------------------------------------------------
source(here::here("analysis/sa1/mcem/mcem_sa1.R"))
source(here::here("analysis/sa1/mcem/fit_xgboost.R"))

# =======================================================
# Sufficient statistics from one E-step draw
# =======================================================

compute_suff_stats <- function(e, Eta_k, venue_type, n_venue_types, P, A_raw) {
  # e        : output of estep()
  # Eta_k    : K x (P-1) current log-odds (used as SA1-level baseline)
  # A_raw    : J x K allocation matrix; A_raw[j,k] = n_{jk} for weighting
  # Returns  : list(S_y, S_delta, S_Omega)

  S_y <- e$y_kp   # K x P expected SA1 vote counts

  # ---- Delta: n_{jk}-weighted mean deviation by venue type ----
  delta_sum <- matrix(0, P - 1, n_venue_types)
  delta_n   <- numeric(n_venue_types)

  for (rec in e$cell_records) {
    if (isTRUE(rec$.__error__)) next
    j        <- rec$j
    v        <- venue_type[j]
    active_k <- rec$active_k
    props_jk <- rec$y_exp / pmax(rowSums(rec$y_exp), 1e-8)

    for (ii in seq_along(active_k)) {
      k      <- active_k[ii]
      w_jk   <- A_raw[j, k]
      p_jk   <- pmax(props_jk[ii, ], 1e-8); p_jk <- p_jk / sum(p_jk)
      eta_jk <- pmin(pmax(logit_from_theta(p_jk), -15), 15)
      dev    <- eta_jk - Eta_k[k, ]
      delta_sum[, v] <- delta_sum[, v] + w_jk * dev
      delta_n[v]     <- delta_n[v] + w_jk
    }
  }

  S_delta      <- sweep(delta_sum, 2, pmax(delta_n, 1e-8), "/")
  S_delta[, 1] <- 0   # reference venue

  # ---- Omega: n_{jk}-weighted (P-1)x(P-1) covariance via outer products ----
  S_Omega <- matrix(0, P - 1, P - 1); xi_n <- 0

  for (rec in e$cell_records) {
    if (isTRUE(rec$.__error__)) next
    j        <- rec$j
    v        <- venue_type[j]
    active_k <- rec$active_k
    props_jk <- rec$y_exp / pmax(rowSums(rec$y_exp), 1e-8)
    for (ii in seq_along(active_k)) {
      k      <- active_k[ii]
      w_jk   <- A_raw[j, k]
      p_jk   <- pmax(props_jk[ii, ], 1e-8); p_jk <- p_jk / sum(p_jk)
      eta_jk <- pmin(pmax(logit_from_theta(p_jk), -15), 15)
      xi     <- eta_jk - Eta_k[k, ] - S_delta[, v]
      S_Omega <- S_Omega + w_jk * (xi %o% xi)
      xi_n    <- xi_n + w_jk
    }
  }
  S_Omega <- S_Omega / max(xi_n, 1e-8)

  list(S_y = S_y, S_delta = S_delta, S_Omega = S_Omega)
}
cat("compute_suff_stats defined\n")

# =======================================================
# M-step operating on accumulated sufficient statistics
# (no parse_cell_records: Delta and omega read directly from S)
# =======================================================

mstep_saem <- function(S, Z, n_k, P,
                       use_xgboost = FALSE,
                       xgb_opts    = list(),
                       gam_k       = 10L) {
  require(mgcv)
  K <- nrow(S$S_y)

  props   <- S$S_y / pmax(rowSums(S$S_y), 1)
  logodds <- t(apply(props, 1, function(p) {
    p <- pmax(p, 1e-8); p <- p / sum(p)
    logit_from_theta(p)
  }))   # K x (P-1)
  # Clamp to finite range so GAM doesn't receive Inf/-Inf responses
  logodds <- pmin(pmax(logodds, -15), 15)

  Eta_k_hat  <- matrix(NA_real_, K, P - 1)
  sigma      <- rep(NA_real_, P - 1)
  model_list <- vector("list", P - 1)

  # Build covariate data frame from Z columns 2..ncol(Z)
  # (column 1 is the intercept; both GAM and XGBoost fit their own)
  z_cols  <- paste0("Z", seq_len(ncol(Z) - 1))
  df_covs <- setNames(as.data.frame(Z[, -1, drop = FALSE]), z_cols)

  if (!use_xgboost) {
    # ── GAM branch ────────────────────────────────────────────────────────
    gam_formula <- as.formula(
      paste("y ~", paste(sprintf("s(%s, k = %d)", z_cols, gam_k), collapse = " + "))
    )
    for (pp in seq_len(P - 1)) {
      df_gam <- cbind(y = logodds[, pp], df_covs, n_k = n_k)
      m      <- gam(gam_formula, data = df_gam, weights = n_k,
                    family = gaussian(), select = TRUE)
      pred   <- predict(m, newdata = df_gam, type = "link")
      pred[!is.finite(pred)] <- mean(pred, na.rm = TRUE)
      Eta_k_hat[, pp]  <- pred
      sigma[pp]        <- sqrt(m$sig2)
      model_list[[pp]] <- m
    }
  } else {
    # ── XGBoost branch ────────────────────────────────────────────────────
    X_mat <- as.matrix(df_covs)
    for (pp in seq_len(P - 1)) {
      xgb_args <- c(list(X = X_mat, y = logodds[, pp], wt = n_k), xgb_opts)
      fit_xgb  <- do.call(fit_xgboost_party, xgb_args)
      pred     <- fit_xgb$eta_hat
      pred[!is.finite(pred)] <- mean(pred, na.rm = TRUE)
      Eta_k_hat[, pp]  <- pred
      sigma[pp]        <- fit_xgb$sigma
      model_list[[pp]] <- fit_xgb
    }
  }

  # Weighted cross-party covariance of GAM/XGBoost residuals — diagnostic
  resid_mat <- logodds - Eta_k_hat
  sigma_cov <- cov.wt(resid_mat, wt = n_k)$cov   # (P-1) x (P-1)

  list(
    Eta_k      = Eta_k_hat,
    Delta      = S$S_delta,
    sigma      = sigma,         # P-1 vector: per-party GAM residual SD (diagonal)
    sigma_cov  = sigma_cov,     # (P-1) x (P-1): full weighted residual covariance
    Omega      = S$S_Omega,     # (P-1) x (P-1) covariance matrix
    model_fits = model_list,    # list of P-1 model objects (gam or xgb)
    gam_fits   = model_list     # backward-compat alias
  )
}
cat("mstep_saem defined\n")

# =======================================================
# Main SAEM loop
# =======================================================

saem_sa1 <- function(A_raw, V_counts, Z,
                     venue_type,
                     n_venue_types = max(venue_type),
                     n_burnin      = 50L,    # alpha_t = 1  (pure MCEM, exploratory)
                     n_saem        = 150L,   # alpha_t decaying (stochastic approx)
                     M             = 10L,    # draws per E-step (small is fine)
                     step_gamma    = 0.7,    # decay exponent; 0.5 < gamma <= 1
                     n_cores       = 4L,
                     verbose       = TRUE,
                     use_xgboost   = FALSE,  # use XGBoost instead of GAM in M-step
                     xgb_opts      = list(), # passed to fit_xgboost_party()
                     gam_k         = 10L     # spline basis dimension per smooth term
                     ) {

  J <- nrow(A_raw); K <- ncol(A_raw); P <- ncol(V_counts)
  n_iter <- n_burnin + n_saem
  n_k    <- colSums(A_raw)

  # ---- Socket cluster (fork-safe in Positron / RStudio) ----
  so_path <- here("analysis/sa1/SamplingTables/burnside_contingency.so")
  cl <- parallel::makeCluster(n_cores)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterEvalQ(cl, { library(here); library(tidyverse) })
  parallel::clusterExport(cl,
    varlist = c("estep_polling_place", "softmax_rows",
                "weighted_table_sample", "so_path"),
    envir = environment())
  parallel::clusterEvalQ(cl, dyn.load(so_path))

  # ---- Initialise at PRAE ----
  n_j   <- rowSums(A_raw)
  B_mat <- t(sweep(A_raw, 2, n_k, "/"))
  Y     <- sweep(V_counts, 1, n_j, "/")
  Theta_k <- B_mat %*% Y
  Theta_k <- pmax(Theta_k, 1e-4); Theta_k <- Theta_k / rowSums(Theta_k)

  Eta_k <- t(apply(Theta_k, 1, logit_from_theta))   # K x (P-1)
  Delta <- matrix(0, P - 1, n_venue_types)
  omega <- diag(0.25, P - 1)   # (P-1) x (P-1) initial covariance matrix

  # ---- Initialise sufficient statistics at PRAE ----
  S <- list(
    S_y     = Theta_k * matrix(n_k, K, P, byrow = FALSE),   # K x P
    S_delta = Delta,                                          # (P-1) x V
    S_Omega = omega                                           # (P-1) x (P-1)
  )

  history <- vector("list", n_iter)

  for (iter in seq_len(n_iter)) {

    # Step size: 1 during burn-in, then (iter - n_burnin)^{-gamma}
    alpha <- if (iter <= n_burnin) 1 else (iter - n_burnin)^(-step_gamma)

    # ---- Simulation step (E-step with small M) ----
    e <- estep(A_raw, V_counts, Eta_k, Delta,
               venue_type, omega = omega,
               M = M, cl = cl)

    # ---- Stochastic approximation step ----
    S_new    <- compute_suff_stats(
      e = e, Eta_k = Eta_k,
      venue_type = venue_type, n_venue_types = n_venue_types, P = P, A_raw = A_raw)
    S$S_y    <- (1 - alpha) * S$S_y    + alpha * S_new$S_y
    S$S_delta <- (1 - alpha) * S$S_delta + alpha * S_new$S_delta
    S$S_Omega <- (1 - alpha) * S$S_Omega + alpha * S_new$S_Omega

    # ---- Maximization step ----
    m     <- mstep_saem(S, Z, n_k, P, use_xgboost = use_xgboost, xgb_opts = xgb_opts, gam_k = gam_k)
    Eta_k <- m$Eta_k
    Delta <- m$Delta
    omega <- m$Omega   # (P-1) x (P-1) covariance matrix

    Theta_k = softmax_rows(Eta_k)

    history[[iter]] <- list(
      iter  = iter,
      alpha = alpha,
      teal = Theta_k[,P-1],
      phase = if (iter <= n_burnin) "burnin" else "saem",
      Delta = Delta,
      sigma = m$sigma,
      # Full weighted residual covariance of GAM fits (diagnostic)
      sigma_cov_diag    = diag(m$sigma_cov),
      sigma_cov_offdiag = m$sigma_cov[upper.tri(m$sigma_cov)],
      # Omega: cell-level cross-party covariance from E-step
      omega_diag    = diag(omega),
      omega_offdiag = omega[upper.tri(omega)]
    )

    if (verbose) {
      cat(sprintf(
        "[%s] iter %3d | alpha = %.4f | max|Delta| = %.4f | mean(diag(Omega)) = %.4f\n",
        if (iter <= n_burnin) "burnin" else "saem  ",
        iter, alpha, max(abs(Delta)), mean(diag(omega))
      ))
    }
  }

  list(
    Eta_k    = Eta_k,
    Theta_k  = softmax_rows(Eta_k),
    Delta    = Delta,
    sigma    = m$sigma,
    omega    = omega,      # (P-1) x (P-1) covariance matrix
    gam_fits = m$gam_fits, # list of P-1 GAM objects from final M-step
    history  = history
  )
}
cat("saem_sa1 defined\n")

saem_uncertainty <- function(saem_fit, A_raw, V_counts, Z,
                             venue_type, n_venue_types,
                             n_impute = 50L, n_cores = 4L, use_xgboost = FALSE, xgb_opts = list()) {
  K   <- ncol(A_raw); P <- ncol(V_counts)
  n_k <- colSums(A_raw)
  n_venues <- ncol(saem_fit$Delta)

  Eta_k <- saem_fit$Eta_k
  Delta <- saem_fit$Delta
  omega <- saem_fit$omega   # (P-1) x (P-1) covariance matrix

  # ---- Socket cluster ----
  so_path <- here("analysis/sa1/SamplingTables/burnside_contingency.so")
  cl <- parallel::makeCluster(n_cores)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterEvalQ(cl, { library(here); library(tidyverse) })
  parallel::clusterExport(cl,
    varlist = c("estep_polling_place", "softmax_rows",
                "weighted_table_sample", "so_path"),
    envir = environment())
  parallel::clusterEvalQ(cl, dyn.load(so_path))

  # Storage for all quantities across imputations
  Theta_imp <- array(0,  c(n_impute, K,        P))
  tau_imp   <- array(0,  c(n_impute, n_venues,  P))       # (a) venue offsets
  sigma_imp <- matrix(0, n_impute,  P - 1)                 # (b) GAM residual SDs
  omega_imp <- array(0,  c(n_impute, P - 1, P - 1))        # (b) cell covariance

  for (b in seq_len(n_impute)) {
    e <- estep(A_raw, V_counts, Eta_k, Delta, venue_type,
               omega, M = 1L, cl = cl)
    S <- compute_suff_stats(e, Eta_k, venue_type, n_venue_types, P, A_raw = A_raw)
    m <- mstep_saem(S, Z, n_k, P, use_xgboost = use_xgboost, xgb_opts = xgb_opts)

    Theta_raw <- softmax_rows(m$Eta_k)

    # (a) venue offsets in re-normalised space (formal parties sum to zero)
    tau_imp[b, , ] <- venue_offsets_pp(
      list(Eta_k = m$Eta_k, Delta = m$Delta, Theta_k = Theta_raw),
      n_k, renorm = TRUE
    )

    # Re-normalise: INF (col P) unchanged; formal vote cols 1:(P-1) rescaled to sum to 1
    # This expresses formal party shares conditional on casting a formal vote
    Theta_b             <- Theta_raw
    Theta_b[, 1:(P-1)] <- Theta_b[, 1:(P-1)] /
                          rowSums(Theta_b[, 1:(P-1), drop = FALSE])
    Theta_imp[b, , ] <- Theta_b

    # (b) sigma (GAM residual SDs, length P-1) and omega ((P-1)x(P-1) covariance)
    sigma_imp[b, ]   <- m$sigma
    omega_imp[b, , ] <- m$Omega
  }

  # ---- Pool: mean and 95% interval across imputations ----
  ci <- function(arr, margin) {
    list(
      mean = apply(arr, margin, mean),
      lo   = apply(arr, margin, quantile, 0.025),
      hi   = apply(arr, margin, quantile, 0.975)
    )
  }

  theta_ci <- ci(Theta_imp, c(2, 3))
  tau_ci   <- ci(tau_imp,   c(2, 3))
  sigma_ci <- ci(sigma_imp, 2)
  omega_ci <- ci(omega_imp, c(2, 3))

  list(
    # SA1-level vote shares
    draws      = Theta_imp,
    theta_mean = theta_ci$mean,
    theta_lo   = theta_ci$lo,
    theta_hi   = theta_ci$hi,
    # (a) Venue offsets on probability scale
    tau_mean   = tau_ci$mean,
    tau_lo     = tau_ci$lo,
    tau_hi     = tau_ci$hi,
    # (b) GAM residual SDs and cell-level covariance
    sigma_mean = sigma_ci$mean,
    sigma_lo   = sigma_ci$lo,
    sigma_hi   = sigma_ci$hi,
    omega_mean = omega_ci$mean,
    omega_lo   = omega_ci$lo,
    omega_hi   = omega_ci$hi
  )
}
cat("saem_uncertainty defined\n")

# =======================================================
# Venue offset helper
# =======================================================

venue_offsets_pp <- function(fit, n_k, renorm = FALSE) {
  # Map Delta (log-odds venue offsets) to probability-scale offsets.
  # For each venue type v:
  #   tau[v, p] = weighted mean over SA1s of (Theta_shifted - Theta_baseline)[p]
  #
  # If renorm = FALSE (default):
  #   Both Theta_shifted and baseline are raw softmax vectors (sum to 1).
  #   All P offsets sum to zero per row.
  #
  # If renorm = TRUE:
  #   Both vectors are re-normalised so cols 1:(P-1) (formal parties) sum to 1
  #   and col P (INF) is left unchanged — matching the saem_uncertainty Theta_b
  #   convention.  The P-1 formal-party offsets sum to zero; col P carries its
  #   own raw offset (venue effect on informal rate).
  #
  # Args:
  #   fit   : needs $Eta_k, $Delta, $Theta_k (raw softmax)
  #   n_k   : SA1 turnout weights
  #   renorm: logical; if TRUE apply formal-vote re-normalisation before differencing

  K        <- nrow(fit$Eta_k)
  P        <- ncol(fit$Theta_k)
  n_venues <- ncol(fit$Delta)

  norm_fn <- if (renorm) {
    function(Th) {
      Th[, 1:(P - 1)] <- Th[, 1:(P - 1)] /
                         rowSums(Th[, 1:(P - 1), drop = FALSE])
      Th
    }
  } else identity

  baseline <- norm_fn(fit$Theta_k)
  tau      <- matrix(0, n_venues, P)

  for (v in seq_len(n_venues)) {
    if (v == 1L) next    # reference venue: offset is zero by definition
    Eta_shifted   <- fit$Eta_k + matrix(fit$Delta[, v], K, P - 1, byrow = TRUE)
    Theta_shifted <- norm_fn(softmax_rows(Eta_shifted))
    delta_theta   <- Theta_shifted - baseline
    tau[v, ]      <- colSums(delta_theta * n_k) / sum(n_k)
  }

  rownames(tau) <- paste0("venue_", seq_len(n_venues))
  tau
}
cat("venue_offsets_pp defined\n")

# =======================================================
# Example usage (guarded)
# =======================================================
if (!interactive()) {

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
  # Columns: intercept, jewish, professional, no_religion, age, lanp, indigenous
  Z_with_intercept <- cbind(1, scale(tmp))

  venue_type <- venue_map[tolower(pp_venue_type)]  # integer codes

  venue_type <- venue_map[classify_venue(rownames(A_raw))]

  cat("done\n\n")

  cat("Fitting SAEM...\n")

  fit_saem <- saem_sa1(
    A_raw         = A_raw,
    V_counts      = V_counts,
    Z             = Z_with_intercept,
    venue_type    = venue_type,
    n_venue_types = length(unique(venue_type)),
    n_burnin      = 3000L,
    n_saem        = 3000L,
    M             = 100L,
    step_gamma    = 0.7,
    n_cores       = 24L,
    gam_k = 3L
  )

  save(fit_saem, file = here("analysis/sa1/mcem/saem_sa1_fit.Rdata"))

  cat("Venue offsets (log-odds):\n")
  print(round(fit_saem$Delta, 3))

  uncertain <- saem_uncertainty(fit_saem, A_raw, V_counts, Z_with_intercept,
                             venue_type, n_venue_types = length(unique(venue_type)),
                             n_impute = 100L, n_cores = 24L)

  save(uncertain, file = here("analysis/sa1/mcem/saem_sa1_uncertainty.Rdata"))
  
}

## inspect output
load(here("analysis/sa1/mcem/saem_sa1_fit.Rdata"), verbose = TRUE)

local({
  n  <- length(fit_saem$history)
  h1 <- fit_saem$history[[1]]
  n_teal    <- length(h1$teal)
  n_sig     <- length(h1$sigma)
  n_scovd   <- length(h1$sigma_cov_diag)
  n_scovod  <- length(h1$sigma_cov_offdiag)
  n_omg     <- length(h1$omega_diag)
  n_omgod   <- length(h1$omega_offdiag)
  n_dv      <- nrow(h1$Delta)
  vn_idx    <- seq(2L, ncol(h1$Delta))   # non-reference venue columns (dynamic)

  iter_v      <- integer(n)
  teal_m      <- matrix(NA_real_, n, n_teal)
  sigma_m     <- matrix(NA_real_, n, n_sig)
  scov_diag_m <- matrix(NA_real_, n, n_scovd)
  scov_od_m   <- matrix(NA_real_, n, n_scovod)
  omega_m     <- matrix(NA_real_, n, n_omg)
  omega_od_m  <- matrix(NA_real_, n, n_omgod)
  delta_ms    <- lapply(vn_idx, function(v) matrix(NA_real_, n, n_dv))

  for (i in seq_len(n)) {
    h <- fit_saem$history[[i]]
    iter_v[i]       <- h$iter
    teal_m[i, ]     <- h$teal
    sigma_m[i, ]    <- h$sigma
    scov_diag_m[i,] <- h$sigma_cov_diag
    scov_od_m[i, ]  <- h$sigma_cov_offdiag
    omega_m[i, ]    <- h$omega_diag
    omega_od_m[i, ] <- h$omega_offdiag
    for (vi in seq_along(vn_idx))
      delta_ms[[vi]][i, ] <- h$Delta[, vn_idx[vi]]
  }

  history_df <<- as_tibble(do.call(cbind, c(
    list(iter_v, teal_m, sigma_m, scov_diag_m, scov_od_m,
         omega_m, omega_od_m), delta_ms
  ))) |>
    setNames(c(
      "iter",
      paste0("teal_",      seq_len(n_teal)),
      paste0("sigma_",     seq_len(n_sig)),
      paste0("scov_diag_", seq_len(n_scovd)),
      paste0("scov_od_",   seq_len(n_scovod)),
      paste0("omega_",     seq_len(n_omg)),
      paste0("omega_od_",  seq_len(n_omgod)),
      unlist(lapply(vn_idx, function(v) paste0("delta", v, "_", seq_len(n_dv))))
    ))
})

# ---- Convergence diagnostics ------------------------------------------------

n_teal_cols <- sum(startsWith(names(history_df), "teal_"))
teal_cols   <- paste0("teal_", seq_len(n_teal_cols))
teal_mat    <- as.matrix(history_df[, teal_cols])

# 1. Mean and SD of Teal share across SA1s
diag_df <- data.frame(
  iter      = history_df$iter,
  teal_mean = rowMeans(teal_mat),
  teal_sd   = apply(teal_mat, 1, sd)
)

p_teal <- diag_df |>
  tidyr::pivot_longer(-iter) |>
  ggplot(aes(iter, value)) +
  geom_line(linewidth = 0.3) +
  facet_wrap(~name, scales = "free_y", ncol = 1,
    labeller = labeller(name = c(teal_mean = "Mean Teal share",
                                 teal_sd   = "SD across SA1s"))) +
  labs(x = "Iteration", y = NULL, title = "Teal vote share across SA1s")

print(p_teal)

# 2. Variance components and venue offsets
log_odds_parties <- c("IND", "GRN", "ON", "LP", "ALP", "Teal")
n_parties        <- length(log_odds_parties)

# Discover which non-reference delta columns are present (dynamic: delta2, delta3, delta4, ...)
delta_prefixes <- sort(unique(
  sub("_[0-9]+$", "", grep("^delta[0-9]+_", names(history_df), value = TRUE))
))
venue_label_map <- c(delta2 = "delta PPVC", delta3 = "delta postal", delta4 = "delta absent")

var_df <- data.frame(
  iter = history_df$iter,
  history_df[, c(
    paste0("sigma_", seq_len(n_parties)),
    paste0("omega_", seq_len(n_parties)),
    unlist(lapply(delta_prefixes, function(px) paste0(px, "_", seq_len(n_parties))))
  )]
)

p_var <- var_df |>
  tidyr::pivot_longer(-iter,
    names_to  = c("param", "party_idx"),
    names_pattern = "(.+)_([0-9]+)") |>
  dplyr::mutate(
    party = log_odds_parties[as.integer(party_idx)],
    param = factor(param,
      levels = c("sigma", "omega", delta_prefixes),
      labels = c("sigma (SA1 SD)", "omega (cell SD)",
                 venue_label_map[delta_prefixes]))
  ) |>
  ggplot(aes(iter, value, colour = party)) +
  geom_line(linewidth = 0.4, alpha = 0.8) +
  facet_wrap(~param, scales = "free_y") +
  labs(x = "Iteration", y = NULL, colour = NULL,
       title = "Variance components & venue offsets") +
  theme(legend.position = "bottom")

print(p_var)

# 3. Alpha-normalised max change in Teal (distinguishes mechanical decay from genuine movement)
alpha_vec  <- sapply(fit_saem$history, `[[`, "alpha")
max_change <- apply(diff(teal_mat), 1, function(x) max(abs(x)))
alpha_mid  <- alpha_vec[-1]   # alpha at the later iteration of each pair

diag_change <- data.frame(
  iter       = history_df$iter[-1],
  raw        = max_change,
  normalised = max_change / alpha_mid
)

p_change <- diag_change |>
  tidyr::pivot_longer(-iter, names_to = "series", values_to = "value") |>
  dplyr::mutate(series = factor(series,
    levels = c("raw", "normalised"),
    labels = c("Raw max |Δ Teal|", "Normalised by α_t"))) |>
  ggplot(aes(iter, value)) +
  geom_line(linewidth = 0.3, alpha = 0.5) +
  geom_smooth(se = FALSE, linewidth = 0.8, colour = "steelblue") +
  scale_y_log10() +
  facet_wrap(~series, ncol = 1, scales = "free_y") +
  labs(x = "Iteration", y = NULL,
       title = "Iteration-to-iteration max change (log scale)")

print(p_change)

# ---- Venue offsets on the probability scale ---------------------------------

venue_names <- c("in-person (ref)", "PPVC", "postal", "absent")
tau <- venue_offsets_pp(fit_saem, n_k, renorm = TRUE)
rownames(tau) <- venue_names[seq_len(nrow(tau))]
colnames(tau) <- colnames(V_counts)

cat("\nVenue offsets (percentage points vs in-person):\n")
print(round(tau * 100, 2))

p_venue <- as.data.frame(tau * 100) |>
  tibble::rownames_to_column("venue") |>
  tidyr::pivot_longer(-venue, names_to = "party", values_to = "offset_pp") |>
  dplyr::filter(venue != "in-person (ref)") |>
  dplyr::mutate(
    party = factor(party, levels = colnames(V_counts)),
    venue = factor(venue, levels = c("PPVC", "postal", "absent"))
  ) |>
  ggplot(aes(x = offset_pp, y = party, fill = offset_pp > 0)) +
  geom_col(width = 0.6) +
  geom_vline(xintercept = 0, linewidth = 0.4) +
  scale_fill_manual(values = c("TRUE" = "#2196F3", "FALSE" = "#E4393C"),
                    guide = "none") +
  facet_wrap(~venue, ncol = 2) +
  scale_x_continuous(labels = function(x) paste0(ifelse(x > 0, "+", ""), x)) +
  labs(x = "Venue offset (pp vs in-person)", y = NULL,
       title = "Venue-type effects on vote share",
       subtitle = "Weighted average over SA1s; offsets sum to zero across parties")

print(p_venue)

## make theta_mean, theta_lo and theta_hi from uncertain be long with columns mean lo and hi, and a party column
dimnames(uncertain$theta_mean) <- list(SA1 = colnames(A_raw), party = colnames(V_counts))
dimnames(uncertain$theta_lo)   <- list(SA1 = colnames(A_raw), party = colnames(V_counts))
dimnames(uncertain$theta_hi)   <- list(SA1 = colnames(A_raw), party = colnames(V_counts))
theta_df <- as.data.frame(uncertain$theta_mean) |>
  tibble::rownames_to_column("SA1") |>
  tidyr::pivot_longer(-SA1, names_to = "party", values_to = "theta_mean") |>
  left_join(
    as.data.frame(uncertain$theta_lo) |>
      tibble::rownames_to_column("SA1") |>
      tidyr::pivot_longer(-SA1, names_to = "party", values_to = "theta_lo"),
    by = c("SA1", "party")
  ) |>
  left_join(
    as.data.frame(uncertain$theta_hi) |>
      tibble::rownames_to_column("SA1") |>
      tidyr::pivot_longer(-SA1, names_to = "party", values_to = "theta_hi"),
    by = c("SA1", "party")
  ) |> 
  left_join(
    tibble(SA1 = colnames(A_raw), n_k = colSums(A_raw)),
    by = "SA1"
  ) |>
  left_join(
    tmp,
    by = "SA1"
  )

plot_df <- theta_df |> filter(party %in% c("Teal", "ALP", "LP", "GRN")) |> 
  pivot_longer(cols=c(sa1_jewish, sa1_professional, Median_age_persons_G02, sa1_lanp, sa1_indigenous),
               names_to = "covariate", values_to = "covariate_value")


ggplot(
  plot_df,
  aes(x = covariate_value, y = theta_mean, ymin = theta_lo, ymax = theta_hi, size = n_k)
  ) +
  geom_smooth(aes(weight = n_k),se=FALSE,method = mgcv::gam, formula = y ~ s(x, k=3)) + 
  geom_point(alpha = 0.15,fill=gray(.92)) +
  geom_errorbar(width = 0.01, alpha = 0.3, size = 0.3) +
  scale_size_continuous(range = c(0.33, 2), guide = "none") +
  facet_grid(rows = vars(party), cols = vars(covariate), scales = "free_x") +
  ylim(0,1) +
  theme_minimal() + 
  theme(legend.position = "none")
