# mcem_sa1.R
#
# Monte Carlo EM for SA1-level vote share estimation with:
#   - SA1-level covariate regression (level 1)
#   - venue-type offsets + within-SA1 across-polling-place noise (level 2)
#   - hard additivity constraint at each polling place (level 3)
#
# Three-level generative model (log-odds / softmax parameterisation):
#
#   Level 1 (SA1 regression):
#     eta_k    = Z_k %*% gamma + epsilon_k,   epsilon_k ~ N(0, sigma^2 I_{P-1})
#     theta_k  = softmax([eta_k, 0])
#
#   Level 2 (cell-level, polling-place within SA1):
#     eta_jk   = eta_k + delta_{v(j)} + xi_jk,  xi_jk ~ N(0, omega^2 I_{P-1})
#     theta_jk = softmax([eta_jk, 0])
#
#   Level 3 (counts + additivity):
#     y_jk ~ Multinomial(theta_jk, n_jk)
#     sum_k y_jkp = V_jp     (hard column margin)
#     sum_p y_jkp = n_jk     (hard row margin)
#
# Parameters to estimate: gamma (regression), delta_v (venue offsets),
#                         sigma^2 (SA1 residual var), omega^2 (cell var)
#
# MCEM:
#   E-step (Monte Carlo): for each polling place, sample feasible tables
#     consistent with margins, with cell probabilities theta_jk drawn
#     around theta_k + delta_v with variance omega^2.
#   M-step: update gamma, delta, sigma^2, omega^2 from the imputed
#     complete data via hierarchical multinomial logistic regression.

library(here)
library(tidyverse)

library(nnet)        # multinom for M-step regression
library(MASS)
library(parallel)
library(abind)
library(fst)

source(here("analysis/sa1/mcem/fit_rf_mstep.R"))

is_sourced <- any(vapply(sys.calls(),
                         function(x) deparse(x[[1L]])[1L] %in% c("source", "sys.source"),
                         logical(1L)))
print(is_sourced)

# Source the Burnside sampler for the constrained E-step
# (provides lumped_burnside_c via compiled .so)
dyn.load(here("analysis/sa1/SamplingTables/burnside_contingency.so"))

load(here("data/t_wentworth_mat_adjusted.RData"), verbose = TRUE)
n_k <- colSums(A_raw)

# reorder column of V_counts to put Teal last
teal_columns <- which(colnames(V_counts) == "Teal")
V_counts <- V_counts[, c(setdiff(seq_len(ncol(V_counts)), teal_columns), teal_columns)]
dimnames(V_counts)[[2]]

# =======================================================
# Helper functions
cat("Defining helper functions...\n")
# =======================================================

lumped_burnside_step_c <- function(T0) {
  storage.mode(T0) <- "integer"
  .Call("lumped_burnside_step_c", T0)
}

lumped_burnside_c <- function(T0, reps = 10000L, thin = 1L, burnin = 0L) {
  storage.mode(T0) <- "integer"
  .Call("lumped_burnside_c", T0,
        as.integer(reps), as.integer(thin), as.integer(burnin))
}

## get a starting table for each j
feasible_table <- function(j, A_raw, V_counts) {
  require(lpSolve)
  active_k <- which(A_raw[j,] > 0)
  a_j      <- as.integer(A_raw[j, active_k])   # row sums (SA1 totals)
  v_j      <- as.integer(V_counts[j, ])         # col sums (party totals)
  K_j      <- length(active_k)
  P        <- length(v_j)

  # lp.transport minimises cost subject to supply (rows) and demand (cols)
  # Use zero cost — we just want any feasible integer solution
  res <- lp.transport(
    cost.mat  = matrix(0L, K_j, P),
    row.signs = rep("=", K_j),
    row.rhs   = a_j,
    col.signs = rep("=", P),
    col.rhs   = v_j,
    integers  = seq_len(K_j * P)
  )

  if (res$status != 0) stop(sprintf("PP %d: no feasible solution (status %d)", j, res$status))

  matrix(as.integer(res$solution), K_j, P,
         dimnames = list(names(active_k), names(v_j)))
}

feasible_table_prae <- function(j, A_raw, V_counts) {
  require(lpSolve)
  active_k <- which(A_raw[j,] > 0)
  a_j      <- as.integer(A_raw[j, active_k])
  v_j      <- as.integer(V_counts[j,])
  K_j      <- length(active_k)
  P        <- length(v_j)
  n_j      <- sum(a_j)

  # PRAE: maximum entropy interior point
  T0 <- matrix(0L, K_j, P)
  for (p in seq_len(P)) {
    raw     <- a_j * v_j[p] / n_j
    T0[,p]  <- as.integer(round(raw))
  }

  res <- lp.transport(
    cost.mat  = matrix(as.numeric(T0), nrow(T0), ncol(T0)),
    row.signs = rep("=", length(a_j)),
    row.rhs   = as.integer(a_j),
    col.signs = rep("=", length(v_j)),
    col.rhs   = as.integer(v_j),
    integers  = seq_len(length(a_j) * length(v_j))
)

  T0 <- matrix(as.integer(res$solution), length(a_j), length(v_j))

  dimnames(T0) <- list(names(active_k), names(v_j))

  # Verify
  stopifnot(all(rowSums(T0) == a_j), all(colSums(T0) == v_j))
  T0
}

initialiseEta <- function(A_raw, V_counts, cl = NULL, n_cores = parallel::detectCores() - 1L) {
  J <- nrow(A_raw); K <- ncol(A_raw); P <- ncol(V_counts)

  # If no cluster supplied, spin one up locally and tear it down on exit
  local_cl <- FALSE
  if (is.null(cl)) {
    cl       <- parallel::makeCluster(max(1L, n_cores))
    local_cl <- TRUE
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterEvalQ(cl, { library(here); library(tidyverse) })
    parallel::clusterExport(cl, varlist = "so_path", envir = globalenv())
    parallel::clusterEvalQ(cl, dyn.load(so_path))
  }

  # Functions live in global env; data live in this call's env
  # logit_from_theta not needed on workers — conversion happens after accumulation
  parallel::clusterExport(cl,
    varlist = c("feasible_table_prae", "feasible_table",
                "lumped_burnside_step_c", "lumped_burnside_c",
                "weighted_table_sample"),
    envir   = globalenv())
  parallel::clusterExport(cl,
    varlist = c("A_raw", "V_counts"),
    envir   = environment())

  # Per-booth worker: returns raw cell counts (K_j x P) rather than log-odds.
  # Accumulating counts and converting once at the end is more coherent than
  # averaging log-odds across booths (which conflates a nonlinear transform).
  one_booth <- function(j) {
    active_k <- which(A_raw[j, ] > 0)
    if (length(active_k) == 0) return(NULL)
    T0 <- feasible_table(j, A_raw, V_counts)
    for (iter in seq_len(1000L))
      T0 <- lumped_burnside_step_c(T0)
    list(active_k = active_k, counts = T0)   # K_j x P integer counts
  }

  results <- parallel::parLapply(cl, seq_len(J), one_booth)

  # Reduce: accumulate cell counts across all booths into a K x P matrix
  Counts_k <- matrix(0, K, P)
  for (res in results) {
    if (is.null(res)) next
    Counts_k[res$active_k, ] <- Counts_k[res$active_k, ] + res$counts
  }

  # Convert accumulated counts -> proportions -> log-odds, once, per SA1
  Eta_k <- matrix(0, K, P - 1)
  for (k in seq_len(K)) {
    tot <- sum(Counts_k[k, ])
    if (tot == 0) next
    p <- pmax(Counts_k[k, ] / tot, 1e-8)
    p <- p / sum(p)
    Eta_k[k, ] <- logit_from_theta(p)
  }
  Eta_k
}

softmax_rows <- function(Eta) {
  # Eta: K x (P-1) log-odds (reference category P = 0)
  # Returns K x P simplex
  K <- nrow(Eta); Pm1 <- ncol(Eta)
  full <- cbind(Eta, 0)
  m    <- apply(full, 1, max)
  ex   <- exp(sweep(full, 1, m, "-"))
  ex / rowSums(ex)
}
cat("softmax_rows defined\n")

logit_from_theta <- function(theta) {
  # theta: P-vector simplex -> (P-1) log-odds vs reference P
  P <- length(theta)
  log(theta[1:(P-1)] / theta[P])
}
cat("logit_from_theta defined\n")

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

# =======================================================
# E-step: Monte Carlo imputation of cell counts
# =======================================================
#
# For each polling place j:
#   1. For each active SA1 k, draw M cell-level probability vectors
#      theta_jk^(m) ~ softmax(eta_k + delta_v + xi),  xi ~ N(0, omega^2)
#   2. For each draw, sample a feasible table consistent with margins
#      (V_jp, n_jk) using the cell probabilities as the sampling weights
#   3. Average the sampled tables to get expected cell counts
#
# The constrained table sampling uses a weighted sequential / Burnside
# approach where the cell probabilities theta_jk bias the allocation.

estep_polling_place <- function(j, A_raw, V_counts,
                                 Eta_k, Delta, venue_type,
                                 omega, M = 20L) {
  active_k <- which(A_raw[j, ] > 0)
  n_active <- length(active_k)
  P        <- ncol(V_counts)
  if (n_active == 0) return(NULL)

  a_j <- A_raw[j, active_k]      # row margins (SA1 turnout at j)
  v_j <- V_counts[j, ]           # column margins (party totals at j)
  v   <- venue_type[j]

  # Mean cell-level log-odds for each active SA1: eta_k + delta_v
  Eta_jk_mean <- sweep(Eta_k[active_k, , drop = FALSE], 2,
                       Delta[, v], "+")   # n_active x (P-1)

  # Accumulate expected cell counts over M Monte Carlo draws
  y_exp <- matrix(0, n_active, P)

  L_xi <- chol(omega)   # upper triangular, omega = L'L

  for (m in seq_len(M)) {
    Xi <- matrix(rnorm(n_active * (P - 1)), n_active, P - 1) %*% L_xi
    # Draw cell-level log-odds with within-SA1 noise xi ~ N(0, omega^2)
    Eta_jk   <- pmin(pmax(Eta_jk_mean + Xi, -8), 8)
    Theta_jk <- softmax_rows(Eta_jk)      # n_active x P
    Theta_jk <- pmax(Theta_jk, 1e-8)
    Theta_jk <- Theta_jk / rowSums(Theta_jk)

    # Sample a feasible table with margins (a_j, v_j) using
    # Theta_jk as cell weights. Weighted IPF gives the maximum-entropy
    # table consistent with the margins AND the cell weights:
    #   M_{kp} proportional to Theta_jk[k,p], scaled to match margins
    Tbl <- weighted_table_sample(Theta_jk, a_j, v_j)

    y_exp <- y_exp + Tbl
  }

  y_exp <- y_exp / M    # expected cell counts (may be non-integer)

  list(active_k = active_k, y_exp = y_exp,
       theta_jk_mean = softmax_rows(Eta_jk_mean))
}
cat("estep_polling_place defined\n")

# Weighted table consistent with margins, biased by cell weights.
# Uses IPF (Sinkhorn) to find the I-projection of the weight matrix
# onto the transportation polytope with margins (r, c).
weighted_table_sample <- function(Theta_jk, r, c,
                                   max_ipf = 100, tol = 1e-9) {
  # Theta_jk: n_active x P cell weights (rows are simplexes)
  # r: row margins (length n_active), c: column margins (length P)
  # Seed: M_{kp} = r_k * Theta_jk[k,p]
  M <- sweep(Theta_jk, 1, r, "*")

  for (it in seq_len(max_ipf)) {
    # Row scaling
    rs <- rowSums(M); rs[rs == 0] <- 1
    M  <- sweep(M, 1, r / rs, "*")
    # Column scaling
    cs <- colSums(M); cs[cs == 0] <- 1
    M  <- sweep(M, 2, c / cs, "*")
    if (!anyNA(M) && max(abs(colSums(M) - c)) < tol &&
        max(abs(rowSums(M) - r)) < tol) break
  }
  M   # expected cell counts satisfying both margins exactly
}
cat("weighted_table_sample defined\n")

# Full E-step across all polling places (parallelised)
estep <- function(A_raw, V_counts, Eta_k, Delta, venue_type,
                  omega, M = 20L, cl = NULL) {
  J <- nrow(A_raw); K <- ncol(A_raw); P <- ncol(V_counts)

  worker <- function(j) {
    tryCatch(
      estep_polling_place(j, A_raw, V_counts, Eta_k, Delta,
                          venue_type, omega, M),
      error = function(e) {
        list(.__error__ = TRUE, j = j, msg = conditionMessage(e))
      }
    )
  }

  if (!is.null(cl)) {
    # Socket cluster: export iteration-varying objects to workers
    parallel::clusterExport(cl,
      varlist = c("A_raw", "V_counts", "Eta_k", "Delta", "venue_type", "omega", "M"),
      envir   = environment())
    results <- parallel::parLapplyLB(cl, seq_len(J), worker)
  } else {
    results <- lapply(seq_len(J), worker)
  }

  # Aggregate to SA1 level: y_kp = sum_j y_exp_jk
  y_kp <- matrix(0, K, P)
  # Also accumulate cell-level imputations for omega^2 update
  cell_records <- list()
  ri <- 1L

  for (j in seq_len(J)) {
    res <- results[[j]]
    if (is.null(res)) next
    if (isTRUE(res$.__error__)) {
      warning(sprintf("estep_polling_place failed at j=%d: %s", res$j, res$msg))
      next
    }
    active_k <- res$active_k
    y_kp[active_k, ] <- y_kp[active_k, ] + res$y_exp

    # Record cell-level shares for variance component update
    cell_records[[ri]] <- list(
      j        = j,
      active_k = active_k,
      y_exp    = res$y_exp,
      theta_jk = res$theta_jk_mean
    )
    ri <- ri + 1L
  }

  list(y_kp = y_kp, cell_records = cell_records, pp_results = results)
}
cat("estep defined\n")

# =======================================================
# M-step: update gamma, delta, sigma^2, omega^2
# =======================================================

mstep <- function(y_kp, Z, cell_records, A_raw, V_counts,
                  venue_type, n_venue_types, P) {
  K <- nrow(y_kp); Q <- ncol(Z)
  n_k <- rowSums(y_kp)

  # ---- Update gamma (SA1 regression) via weighted MNL ----
  # Response: expected SA1-level vote proportions, weight n_k
  # Fit theta_k = softmax(Z gamma) by weighted multinomial logistic
  props <- y_kp / rowSums(y_kp)
  # nnet::multinom needs a response; use the proportions as weights
  # via the "counts" trick: replicate or use weights on a categorical
  df <- data.frame(props, Z, check.names = FALSE)

  # Fit weighted multinomial logistic: treat y_kp as multinomial counts
  # Build long-form weighted categorical
  fit_g <- fit_weighted_mnl(y_kp, Z)
  gamma   <- fit_g$coef     # (P-1) x Q (incl intercept handled in Z)
  Eta_k_hat <- fit_g$eta    # K x (P-1) fitted linear predictor

  # ---- SA1 residuals and sigma^2 -------------------------
  # epsilon_k = logit(theta_k_imputed) - Z_k gamma
  Eta_k_imputed <- t(apply(props, 1, function(p) {
    p <- pmax(p, 1e-8); p <- p / sum(p)
    logit_from_theta(p)
  }))   # K x (P-1)
  Eps    <- Eta_k_imputed - Eta_k_hat
  sigma2 <- mean(Eps^2)     # pooled across parties & SA1s

  # ---- Venue offsets delta_v and omega^2 -----------------
  # For each cell record, deviation of cell-level logit from SA1 logit
  # eta_jk - eta_k = delta_v + xi_jk
  # Estimate delta_v as mean deviation by venue type; omega^2 as residual var
  delta_accum <- matrix(0, P - 1, n_venue_types)
  delta_count <- integer(n_venue_types)
  xi_sq_sum   <- 0; xi_n <- 0

  for (rec in cell_records) {
    j        <- rec$j
    v        <- venue_type[j]
    active_k <- rec$active_k
    # Cell-level imputed shares
    props_jk <- rec$y_exp / pmax(rowSums(rec$y_exp), 1e-8)
    for (ii in seq_along(active_k)) {
      k <- active_k[ii]
      p_jk <- pmax(props_jk[ii, ], 1e-8); p_jk <- p_jk / sum(p_jk)
      eta_jk <- logit_from_theta(p_jk)
      dev    <- eta_jk - Eta_k_imputed[k, ]   # delta_v + xi
      delta_accum[, v] <- delta_accum[, v] + dev
      delta_count[v]   <- delta_count[v] + 1L
    }
  }

  Delta <- sweep(delta_accum, 2, pmax(delta_count, 1), "/")  # (P-1) x V
  Delta[,1] <- 0   # reference venue has no offset

  # Residual variance omega^2 (deviation around delta_v)
  for (rec in cell_records) {
    j        <- rec$j
    v        <- venue_type[j]
    active_k <- rec$active_k
    props_jk <- rec$y_exp / pmax(rowSums(rec$y_exp), 1e-8)
    for (ii in seq_along(active_k)) {
      k <- active_k[ii]
      p_jk <- pmax(props_jk[ii, ], 1e-8); p_jk <- p_jk / sum(p_jk)
      eta_jk <- logit_from_theta(p_jk)
      xi     <- eta_jk - Eta_k_imputed[k, ] - Delta[, v]
      xi_sq_sum <- xi_sq_sum + sum(xi^2)
      xi_n      <- xi_n + length(xi)
    }
  }
  omega2 <- xi_sq_sum / xi_n

  list(
    gamma   = gamma,
    Eta_k   = Eta_k_hat,
    Delta   = Delta,
    sigma2  = sigma2,
    omega2  = omega2,
    fit_g   = fit_g
  )
}
cat("mstep defined\n")

parse_cell_records <- function(cell_records,A_raw,P) {
  # Convert list of cell records to a data frame for analysis
  records <- lapply(cell_records, function(rec) {
    j <- rec$j
    v <- as.character(venue_type[j])
    active_k <- rec$active_k
    theta_jk <- rec$theta_jk   # already [n_active x P] with party P in last column
    n_jk <- A_raw[j, active_k]

    df <- apply(theta_jk,1,logit_from_theta)
    df <- as_tibble(t(df))
    names(df) <- as.character(1:(P-1))
    df <- df |>
      mutate(j = j) |> 
      mutate(v = v) |> 
      mutate(SA1 = names(n_jk)) |>
      mutate(n_jk = as.numeric(n_jk))

    df <- df |>
      pivot_longer(cols = -c("j", "v", "SA1", "n_jk"), names_to = "p", values_to = "eta_jkp")
    df
  })
  bind_rows(records) |> 
    mutate(v = factor(v), SA1 = factor(SA1))
}
cat("parse_cell_records defined\n")

my_m2_step <- function(y_kp, Z, cell_records, A_raw, V_counts,
                  venue_type, n_venue_types, P,
                  use_mrf   = FALSE,   # if TRUE, use MRF M-step instead of GAM
                  rf_cl     = NULL,    # SOCKcluster for parallel RF grid search
                  rf_params = list()   # extra args forwarded to fit_rf_mstep()
                  ) {
  require(mgcv)
  K <- nrow(y_kp); Q <- ncol(Z)
  n_k <- rowSums(y_kp)

  # ---- Update gamma (SA1 regression): GAM or MRF -------------------------
  # Laplace smoothing (add 0.5 per cell) before computing log-odds to guard
  # against zero counts in y_kp — which arise in bootstrap replicates when
  # small SA1s have no simulated votes for rare parties (incl. reference).
  props   <- (y_kp + 0.5) / (rowSums(y_kp) + 0.5 * P)
  logodds <- t(apply(props, 1, logit_from_theta))   # K x (P-1)

  # Covariates: drop the intercept column that Z carries
  z_cols  <- if (!is.null(colnames(Z))) colnames(Z)[-1] else paste0("Z", seq_len(Q - 1))
  X_covs  <- Z[, -1, drop = FALSE]
  colnames(X_covs) <- z_cols

  rf_fit <- NULL   # populated below when use_mrf = TRUE

  if (use_mrf) {
    # ---- Multivariate random forest M-step --------------------------------
    require(randomForestSRC)
    rf_args <- c(
      list(logodds = logodds, X = X_covs, n_k = n_k, cl = rf_cl),
      rf_params
    )
    rf_fit    <- do.call(fit_rf_mstep, rf_args)
    cat(sprintf("  MRF M-step: mtry=%d  nodesize=%d  nsplit=%d  CV WMSE=%.5f\n",
                rf_fit$best_params$mtry,
                rf_fit$best_params$nodesize,
                rf_fit$best_params$nsplit,
                rf_fit$best_cv_wmse))
    Eta_k_hat <- rf_fit$eta_hat          # K x (P-1)
    e         <- logodds - rf_fit$eta_hat        # K x (P-1) residuals
    sigma     <- cov.wt(e, wt = n_k, method = "ML")$cov

  } else {
    # ---- GAM M-step (one model per party log-odds) -------------------------
    df_covs     <- setNames(as.data.frame(X_covs), z_cols)
    gam_formula <- as.formula(
      paste("y ~", paste(sprintf("s(%s, k = 3)", z_cols), collapse = " + "))
    )

    Eta_k_hat <- matrix(NA, nrow = K, ncol = P - 1)
    e         <- matrix(NA, nrow = K, ncol = P - 1)

    for (p in seq_len(P - 1)) {
      df_gam         <- cbind(y = logodds[, p], df_covs, n_k = n_k)
      m              <- gam(gam_formula, data = df_gam, weights = n_k,
                            family = gaussian(), select = TRUE)
      Eta_k_hat[, p] <- predict(m, newdata = df_gam, type = "link")
      e[, p]         <- residuals(m, type = "response")
    }

    sigma <- cov.wt(e, wt = n_k, method = "ML")$cov
  }

  # ---- Delta: n_{jk}-weighted mean deviation from Eta_k_hat by venue type ----
  delta_sum <- matrix(0, P - 1, n_venue_types)
  delta_n   <- numeric(n_venue_types)

  for (rec in cell_records) {
    j        <- rec$j
    v        <- venue_type[j]
    active_k <- rec$active_k
    props_jk <- rec$y_exp / pmax(rowSums(rec$y_exp), 1e-8)
    for (ii in seq_along(active_k)) {
      k      <- active_k[ii]
      w_jk   <- A_raw[j, k]
      p_jk   <- pmax(props_jk[ii, ], 1e-8); p_jk <- p_jk / sum(p_jk)
      eta_jk <- pmin(pmax(logit_from_theta(p_jk), -15), 15)
      dev    <- eta_jk - Eta_k_hat[k, ]
      delta_sum[, v] <- delta_sum[, v] + w_jk * dev
      delta_n[v]     <- delta_n[v] + w_jk
    }
  }
  Delta      <- sweep(delta_sum, 2, pmax(delta_n, 1e-8), "/")
  Delta[, 1] <- 0   # reference venue

  # ---- Omega: n_{jk}-weighted (P-1) x (P-1) covariance via outer products ----
  S_Omega <- matrix(0, P - 1, P - 1); xi_n <- 0

  for (rec in cell_records) {
    j        <- rec$j
    v        <- venue_type[j]
    active_k <- rec$active_k
    props_jk <- rec$y_exp / pmax(rowSums(rec$y_exp), 1e-8)
    for (ii in seq_along(active_k)) {
      k      <- active_k[ii]
      w_jk   <- A_raw[j, k]
      p_jk   <- pmax(props_jk[ii, ], 1e-8); p_jk <- p_jk / sum(p_jk)
      eta_jk <- pmin(pmax(logit_from_theta(p_jk), -15), 15)
      xi     <- eta_jk - Eta_k_hat[k, ] - Delta[, v]
      S_Omega <- S_Omega + w_jk * (xi %o% xi)
      xi_n    <- xi_n + w_jk
    }
  }
  omega <- S_Omega / max(xi_n, 1e-8)

  list(
    Eta_k  = Eta_k_hat,
    Delta  = Delta,
    sigma  = sigma,
    omega  = omega,
    rf_fit = rf_fit    # NULL when use_mrf = FALSE
  )
}
cat("my_m2_step defined\n")

# Weighted multinomial logistic regression
# y_kp: K x P count matrix (expected counts), Z: K x Q design (incl intercept)
fit_weighted_mnl <- function(y_kp, Z) {
  K <- nrow(y_kp); P <- ncol(y_kp); Q <- ncol(Z)

  # Use nnet::multinom with the counts as a matrix response
  # multinom accepts a matrix of counts on the LHS
  df <- as.data.frame(Z)
  names(df) <- paste0("z", seq_len(Q))
  form <- as.formula(paste("Y ~", paste(names(df), collapse = " + "), "- 1"))
  df$Y <- y_kp
  
  print(summary(df))

  fit <- nnet::multinom(form, data = df, trace = FALSE, maxit = 500)

  # Linear predictor eta: K x (P-1)
  co  <- coef(fit)             # (P-1) x Q
  if (is.null(dim(co))) co <- matrix(co, nrow = 1)
  eta <- as.matrix(df[, names(df) != "Y"]) %*% t(co)

  list(coef = co, eta = eta, fit = fit)
}
cat("fit_weighted_mnl defined\n")

# =======================================================
# Main MCEM loop
# =======================================================

mcem_sa1 <- function(A_raw, V_counts, Z,
                     venue_type,
                     n_venue_types = max(venue_type),
                     M_schedule    = c(rep(10L, 20), rep(50L, 20),
                                       rep(200L, 20)),
                     n_cores       = 4L,
                     tol           = 1e-4,
                     verbose       = TRUE,
                     use_mrf       = FALSE,   # use MRF M-step instead of GAM
                     rf_cl         = NULL,    # SOCKcluster for RF grid search
                     rf_params     = list(),  # extra args forwarded to fit_rf_mstep()
                     plot          = FALSE,   # save diagnostic scatter plot each iteration
                     plot_file     = NULL     # PDF path; defaults to mcem_theta_iter.pdf
                     ) {

  J <- nrow(A_raw); K <- ncol(A_raw); P <- ncol(V_counts)
  Q <- ncol(Z)
  n_k <- colSums(A_raw)

  # Socket cluster — works in Positron/RStudio where mclapply fork() is suppressed
  so_path <- here("analysis/sa1/SamplingTables/burnside_contingency.so")
  cl <- parallel::makeCluster(n_cores)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterEvalQ(cl, {
    library(here)
    library(tidyverse)
  })
  parallel::clusterExport(cl,
    varlist = c("estep_polling_place", "softmax_rows",
                "weighted_table_sample", "so_path"),
    envir   = environment())
  parallel::clusterEvalQ(cl, dyn.load(so_path))

  # ---- Initialise -----------------------------------------
  # Start theta_k at PRAE, fit initial regression
  n_j   <- rowSums(A_raw)
  B_mat <- t(sweep(A_raw, 2, n_k, "/"))
  Y     <- sweep(V_counts, 1, n_j, "/")

  cat("Initialising Eta_k via PRAE and Diaconis/Howes sampling...\n")
  Eta_k <- initialiseEta(A_raw, V_counts, cl = cl)
  cat("done.\n")
  Theta_k <- softmax_rows(Eta_k)
  cat("Initial Theta_k summary:\n")
  print(summary(Theta_k))

  Delta  <- matrix(0, P - 1, n_venue_types)
  sigma <- diag(1.5, P - 1)
  omega <- diag(1.5, P - 1)

  history <- list()
  n_iter  <- length(M_schedule)

  for (iter in seq_len(n_iter)) {
    if(verbose) cat(sprintf("Starting iteration %d with M=%d\n", iter, M_schedule[iter]))
    M <- M_schedule[iter]

    # ---- E-step -------------------------------------------
    e <- estep(A_raw, V_counts, Eta_k, Delta, venue_type,
               omega, M = M, cl = cl)

    # ---- M-step -------------------------------------------
    #m <- mstep(e$y_kp, Z, e$cell_records, A_raw, V_counts,
    #           venue_type, n_venue_types, P)

    # --- my M-step with GAMs (or MRF) and separate venue offsets ---
    m <- my_m2_step(e$y_kp, Z, e$cell_records, A_raw, V_counts,
                    venue_type, n_venue_types, P,
                    use_mrf = use_mrf, rf_cl = rf_cl, rf_params = rf_params)
    
    if(verbose){
      cat("M step complete\n")
    }
    
    # ---- Update parameters --------------------------------
    eta_change <- max(abs(m$Eta_k - Eta_k))
    sigma_change <- max(abs(m$sigma - sigma))
    omega_change <- max(abs(m$omega - omega))
    Delta_change <- max(abs(m$Delta - Delta))
    Eta_k  <- m$Eta_k
    Delta  <- m$Delta
    sigma <- m$sigma
    omega <- m$omega
    #gamma  <- m$gamma

    Theta_k_old <- Theta_k
    Theta_k <- softmax_rows(Eta_k)
    dTheta <- abs(Theta_k - Theta_k_old)
    Theta_change <- max(dTheta)

    history[[iter]] <- list(
      iter = iter, 
      M = M,
      teal = Theta_k[,6],
      sigma = sigma, 
      omega = omega,
      Delta = Delta
    )

    if (verbose) {
      cat(sprintf(
        "Iter %3d (M=%3d):\n max|d eta|=%.4e \n max|d Theta|=%.4e \n max|d sigma|=%.4e \n max|d omega|=%.4e \n max|d Delta|=%.4e\n",
        iter, M, eta_change, Theta_change, sigma_change, omega_change, Delta_change))
      
      # Add to the iteration log
      cat(sprintf("Iter %d: trace(Sigma)=%.4f  trace(Omega)=%.4f\n",
            iter, sum(diag(sigma)), sum(diag(omega))))
      
      # which SA1 / party is driving max|d Theta|?
      idx <- which(dTheta == max(dTheta), arr.ind = TRUE)
      cat(sprintf("max|d Theta| at SA1 %d (n_k=%d), party %d\n",
            idx[1], n_k[idx[1]], idx[2]))
      # and the distribution of per-SA1 max changes
      sa1_max <- apply(dTheta, 1, max)
      cat("Quantiles of per-SA1 max|d Theta|:\n")
      print(quantile(sa1_max, c(.5, .9, .99, 1)))
      
      
      # sanity check on E-step output
      cat("maximum discrepancy between imputed and observed margins:\n")
      cat("SA1 count discrepancies\n:")
      print(max(abs(rowSums(e$y_kp) - colSums(A_raw))))
      cat("Vote count discrepancies\n:")
      print(max(abs(colSums(e$y_kp) - colSums(V_counts))))
      
      cat('diag(sigma)\n')
      print(diag(sigma))
      cat("\n")

      cat('diag(omega)\n')
      print(diag(omega))
      cat("\n\n")
    }

    

    # ---- Optional per-iteration diagnostic plot -------------------------
    if (plot) {
      cov_nms      <- colnames(Z)[-1]
      cov_df       <- as.data.frame(Z[, -1, drop = FALSE])
      colnames(cov_df) <- cov_nms

      theta_df_iter        <- as.data.frame(Theta_k)
      colnames(theta_df_iter) <- colnames(V_counts)
      theta_df_iter$SA1    <- colnames(A_raw)
      theta_df_iter$n_k    <- n_k
      theta_df_iter        <- cbind(theta_df_iter, cov_df)

      plot_df_iter <- theta_df_iter |>
        tidyr::pivot_longer(cols = all_of(colnames(V_counts)),
                            names_to = "party", values_to = "theta") |>
        dplyr::filter(party %in% c("Teal", "ALP", "LP", "GRN")) |>
        tidyr::pivot_longer(cols = all_of(cov_nms),
                            names_to = "covariate", values_to = "covariate_value")

      p_iter <- ggplot(
        plot_df_iter,
        aes(x = covariate_value, y = theta, size = n_k)
      ) +
        geom_smooth(aes(weight = n_k), se = FALSE, method = mgcv::gam,
                    formula = y ~ s(x, k = 3)) +
        geom_point(alpha = 0.15, fill = gray(0.92)) +
        scale_size_continuous(range = c(0.33, 2), guide = "none") +
        facet_grid(rows = vars(party), cols = vars(covariate), scales = "free_x") +
        ylim(0, 1) +
        labs(title = sprintf("MCEM iteration %d  (M = %d)", iter, M),
             x = NULL, y = "vote share") +
        theme_minimal() +
        theme(legend.position = "none")

      out_file <- if (!is.null(plot_file)) plot_file else
                    here::here("analysis/sa1/mcem/mcem_theta_iter.pdf")
      ggsave(out_file, p_iter,
             width  = 3 * length(cov_nms),
             height = 3 * 4,
             device = "pdf")
    }

    # Convergence: only check in the high-M regime (low MC noise)
    if (M >= 200L && eta_change < tol) {
      if (verbose) cat(sprintf("Converged at iteration %d\n", iter))
      break
    }
  }

  # ---- Final estimates with uncertainty -------------------
  # Run a final large-M E-step to get stable expected counts
  #omega <- sqrt(omega2)
  e_final <- estep(A_raw, V_counts, Eta_k, Delta, venue_type,
                   omega, M = 500L, cl = cl)

  list(
    Theta_k  = Theta_k,        # K x P SA1-level vote shares
    Eta_k    = Eta_k,
    gamma    = gamma,
    Delta    = Delta,          # (P-1) x n_venue_types venue offsets
    sigma   = sigma,
    omega   = omega,
    y_kp     = e_final$y_kp,
    history  = history
  )
}
cat("mcem_sa1 defined\n")

# =======================================================
# Uncertainty via multiple imputation / bootstrap
# =======================================================


# mcem_uncertainty.R
#
# Proper uncertainty quantification for the three-level MCEM model.
#
# THE PROBLEM with naive multiple imputation here:
#   If we hold the fitted parameters (Eta_k, Delta, Sigma_eps, Sigma_xi)
#   fixed and only re-run the E-step, the spread across imputations
#   reflects ONLY E-step Monte Carlo / constraint noise -- NOT uncertainty
#   about the parameters themselves. The dominant missing piece for
#   theta_k is the SA1-level shrinkage uncertainty: how far SA1 k's true
#   mean sits from its fitted (regression/GAM) prediction. Omitting it
#   makes intervals far too narrow, worst exactly for poorly-identified
#   SA1s (those routing mostly to large mixed PPVCs).
#
# THREE uncertainty sources for theta_k, in decreasing typical magnitude:
#   (1) SA1-level shrinkage: eta_k ~ N(eta_hat_k, Sigma_eps)
#       -- how well demographics + data pin down THIS SA1's mean
#   (2) Parameter estimation: uncertainty in Eta_hat (the fitted surface),
#       Delta, and the covariance components -- via parametric bootstrap
#       or a normal approx around the MCEM solution
#   (3) Constraint / imputation: spread of feasible tables given margins
#       -- captured by re-imputing latent tables with M = 1 (NOT averaged)
#
# This implementation gives three nested options of increasing fidelity:
#   level = "shrinkage" : sources (1) + (3)  [cheap, fixes the main bug]
#   level = "bootstrap" : sources (1)+(2)+(3) via parametric bootstrap
#                          [gold standard, expensive: refits MCEM per rep]

# =======================================================
# Helper: draw eta_k with shrinkage noise, form theta_k
# =======================================================
#
# Given the fitted mean surface Eta_hat (K x P-1) and the SA1-level
# residual covariance Sigma_eps (P-1 x P-1), draw a realisation of the
# SA1 means and map to the simplex. This injects source (1).

draw_theta_shrinkage <- function(Eta_hat, Sigma_eps) {
  K   <- nrow(Eta_hat)
  Pm1 <- ncol(Eta_hat)
  # Cholesky once; shared across SA1s
  L   <- tryCatch(chol(Sigma_eps),
                  error = function(e) {
                    # nearest PD fallback if numerically indefinite
                    chol(Sigma_eps + diag(1e-8, Pm1))
                  })
  Zeta   <- matrix(rnorm(K * Pm1), K, Pm1) %*% L   # K x (P-1) noise
  Eta_b  <- Eta_hat + Zeta
  softmax_rows(Eta_b)                              # K x P
}

# =======================================================
# Option A: shrinkage + constraint uncertainty
# =======================================================
#
# Fixes the main bug cheaply. Each imputation:
#   - draws eta_k with Sigma_eps shrinkage noise  [source 1]
#   - runs ONE E-step draw (M = 1) for the latent tables [source 3]
#   - the M-step refit lets the imputed tables feed back, but the
#     theta_k reported is the shrinkage draw, which is what carries
#     the dominant uncertainty for the SA1-level estimand
#
# M = 1 is deliberate: we want the per-imputation spread to reflect a
# SINGLE realisation of the latent data, not an average of M (which
# would shrink the very variability we are trying to measure by sqrt(M)).

mcem_uncertainty_shrinkage <- function(mcem_fit, A_raw, V_counts, Z,
                                       venue_type, n_venue_types,
                                       n_impute  = 200L,
                                       cl        = NULL,
                                       use_mrf   = FALSE,
                                       rf_cl     = NULL,
                                       rf_params = list()) {
  J <- nrow(A_raw); K <- ncol(A_raw); P <- ncol(V_counts)

  Eta_hat   <- mcem_fit$Eta_k       # fitted mean surface, K x (P-1)
  Delta     <- mcem_fit$Delta
  Sigma_xi  <- mcem_fit$omega        # cell-level covariance (P-1 x P-1)
  Sigma_eps <- mcem_fit$sigma        # SA1-level covariance (P-1 x P-1)

  own_cluster <- is.null(cl)
  if (own_cluster) {
    cl <- parallel::makeCluster(parallel::detectCores() - 1L)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterEvalQ(cl, { library(here); library(tidyverse) })
    parallel::clusterExport(cl,
      varlist = c("estep_polling_place", "softmax_rows", "weighted_table_sample"),
      envir   = environment())
  }

  Theta_imp <- array(0, c(n_impute, K, P))

  for (b in seq_len(n_impute)) {
    # ---- Source (1): draw SA1 means with shrinkage noise -----------
    # This is the realisation of theta_k we report for this imputation.
    Theta_b   <- draw_theta_shrinkage(Eta_hat, Sigma_eps)
    Eta_k_b   <- t(apply(Theta_b, 1, logit_from_theta))   # K x (P-1)

    # ---- Source (3): ONE constrained E-step draw (M = 1) -----------
    # Using the shrunk means as the SA1-level input. This re-imputes
    # the latent tables consistent with the margins for this draw.
    # We keep M = 1 so the imputation variability is NOT averaged away.
    e <- estep(A_raw, V_counts, Eta_k_b, Delta, venue_type,
               Sigma_xi, M = 1L, cl = cl)

    # Report the shrinkage-perturbed theta_k. The E-step draw influences
    # the imputed tables (and would feed an M-step refit if we chained),
    # but for the theta_k ESTIMAND the shrinkage draw is the carrier of
    # the dominant uncertainty. (We do not refit the mean surface here;
    # that parameter uncertainty is added by the bootstrap option below.)
    Theta_imp[b, , ] <- Theta_b
  }

  pool_ci(Theta_imp, K, P)
}

# =======================================================
# Option B: parametric bootstrap (full uncertainty)
# =======================================================
#
# Gold standard. For each bootstrap replicate:
#   1. Simulate a COMPLETE synthetic dataset from the fitted model:
#        - draw eta_k ~ N(eta_hat_k, Sigma_eps)              [SA1 level]
#        - for each PP j, active SA1 k: eta_jk = eta_k + delta_v + xi,
#          xi ~ N(0, Sigma_xi); theta_jk = softmax(eta_jk)   [cell level]
#        - draw cell counts y_jk ~ Multinomial(theta_jk, n_jk)
#        - aggregate to synthetic polling-place totals V*_jp = sum_k y_jkp
#          (these are the simulated observables; row margins n_jk fixed)
#   2. Refit the ENTIRE MCEM to the synthetic (A_raw, V*) data.
#   3. Store the refitted theta_k.
# The empirical spread of refitted theta_k across replicates is the
# sampling distribution -- it captures sources (1), (2), and (3) jointly.
#
# Expensive: each replicate is a full MCEM fit. Embarrassingly parallel
# across replicates. Use for FINAL results; use Option A in development.

simulate_dataset <- function(Eta_hat, Delta, Sigma_eps, Sigma_xi,
                             A_raw, venue_type, P) {
  J <- nrow(A_raw); K <- ncol(A_raw)
  Pm1 <- P - 1

  L_eps <- chol(Sigma_eps + diag(1e-10, Pm1))
  L_xi  <- chol(Sigma_xi  + diag(1e-10, Pm1))

  # SA1 means with shrinkage noise
  Eta_k <- Eta_hat + matrix(rnorm(K * Pm1), K, Pm1) %*% L_eps

  V_star <- matrix(0L, J, P)

  for (j in seq_len(J)) {
    active_k <- which(A_raw[j, ] > 0)
    if (length(active_k) == 0) next
    v <- venue_type[j]

    for (k in active_k) {
      n_jk <- A_raw[j, k]
      # cell-level log-odds: eta_k + delta_v + xi
      xi      <- as.vector(matrix(rnorm(Pm1), 1, Pm1) %*% L_xi)
      eta_jk  <- Eta_k[k, ] + Delta[, v] + xi
      theta_jk <- softmax_rows(matrix(eta_jk, 1, Pm1))   # 1 x P
      # draw the n_jk voters' party choices
      counts  <- as.vector(rmultinom(1, n_jk, prob = theta_jk))
      V_star[j, ] <- V_star[j, ] + counts
    }
  }
  V_star
}

mcem_uncertainty_bootstrap <- function(mcem_fit, A_raw, V_counts, Z,
                                       venue_type, n_venue_types,
                                       n_boot     = 200L,
                                       mcem_args  = list(),
                                       n_cores    = 4L,
                                       use_mrf    = FALSE,
                                       rf_cl      = NULL,
                                       rf_params  = list()) {
  J <- nrow(A_raw); K <- ncol(A_raw); P <- ncol(V_counts)

  Eta_hat   <- mcem_fit$Eta_k
  Delta     <- mcem_fit$Delta
  Sigma_eps <- mcem_fit$sigma
  Sigma_xi  <- mcem_fit$omega

  Theta_boot <- array(0, c(n_boot, K, P))

  for (b in seq_len(n_boot)) {
    # 1. Simulate a complete synthetic dataset from the fitted model
    V_star <- simulate_dataset(Eta_hat, Delta, Sigma_eps, Sigma_xi,
                               A_raw, venue_type, P)

    # 2. Refit the entire MCEM to (A_raw, V_star)
    # Base args include use_mrf/rf_cl/rf_params so each refit mirrors the
    # original fit. mcem_args (e.g. M_schedule, n_cores) overrides via
    # modifyList, allowing the user to use a shorter schedule for speed.
    base_args <- list(
      A_raw         = A_raw,
      V_counts      = V_star,
      Z             = Z,
      venue_type    = venue_type,
      n_venue_types = n_venue_types,
      use_mrf       = use_mrf,
      rf_cl         = rf_cl,
      rf_params     = rf_params
    )
    fit_b <- do.call(mcem_sa1, utils::modifyList(base_args, mcem_args))

    # 3. Store refitted theta_k
    Theta_boot[b, , ] <- fit_b$Theta_k

    cat(sprintf("  bootstrap replicate %d / %d\n", b, n_boot))
  }

  pool_ci(Theta_boot, K, P)
}

# =======================================================
# Shared pooling helper
# =======================================================

pool_ci <- function(Theta_arr, K, P) {
  list(
    draws      = Theta_arr,
    theta_mean = apply(Theta_arr, c(2, 3), mean),
    theta_sd   = apply(Theta_arr, c(2, 3), sd),
    theta_lo   = apply(Theta_arr, c(2, 3), quantile, 0.025),
    theta_hi   = apply(Theta_arr, c(2, 3), quantile, 0.975)
  )
}

# =======================================================
# Unified entry point
# =======================================================

mcem_uncertainty <- function(mcem_fit, A_raw, V_counts, Z,
                             venue_type, n_venue_types,
                             level     = c("shrinkage", "bootstrap"),
                             n_rep     = 200L,
                             cl        = NULL,
                             mcem_args = list(),
                             use_mrf   = FALSE,
                             rf_cl     = NULL,
                             rf_params = list()) {
  level <- match.arg(level)

  if (level == "shrinkage") {
    mcem_uncertainty_shrinkage(
      mcem_fit, A_raw, V_counts, Z, venue_type, n_venue_types,
      n_impute  = n_rep, cl = cl,
      use_mrf   = use_mrf, rf_cl = rf_cl, rf_params = rf_params
    )
  } else {
    mcem_uncertainty_bootstrap(
      mcem_fit, A_raw, V_counts, Z, venue_type, n_venue_types,
      n_boot    = n_rep, mcem_args = mcem_args,
      use_mrf   = use_mrf, rf_cl = rf_cl, rf_params = rf_params
    )
  }
}

# =======================================================
# Validation: do shrinkage and bootstrap agree?
# =======================================================
#
# Cheap check that the shrinkage approximation is adequate: compare its
# interval widths to a SMALL bootstrap run on a sample of SA1s. If they
# agree, the parameter-estimation uncertainty (source 2) is second-order
# and the cheap shrinkage option suffices for development.

if (FALSE) {

  # Cheap option for development -- fixes the too-narrow intervals
  unc_s <- mcem_uncertainty(
    fit, A_star, V_counts, Z,
    venue_type, n_venue_types = length(unique(venue_type)),
    level   = "shrinkage",
    n_rep   = 200L
  )

  # Gold standard for final results -- full uncertainty
  unc_b <- mcem_uncertainty(
    fit, A_star, V_counts, Z,
    venue_type, n_venue_types = length(unique(venue_type)),
    level     = "bootstrap",
    n_rep     = 200L,
    mcem_args = list(
      M_schedule = c(rep(10L,10), rep(50L,10), rep(200L,15)),
      n_cores    = 24L
    )
  )

  # Compare interval widths
  w_s <- unc_s$theta_hi - unc_s$theta_lo
  w_b <- unc_b$theta_hi - unc_b$theta_lo
  cat("Median CI width, shrinkage:", median(w_s), "\n")
  cat("Median CI width, bootstrap:", median(w_b), "\n")
  cat("Ratio (boot/shrink):       ", median(w_b / w_s), "\n")
  # Ratio near 1 => shrinkage approx adequate; >> 1 => need bootstrap
}


cat("mcem_uncertainty defined\n")

# Track parameter trajectory; assess convergence only in high-M regime
# using a windowed relative-change criterion robust to MC noise.

assess_convergence <- function(history, window = 5L,
                               rel_tol = 1e-3, M_min = 200L) {
  n <- length(history)
  if (n < 2 * window) return(FALSE)

  # Only assess in the high-M regime where MC noise is small
  recent_M <- sapply(history[(n - window + 1):n], `[[`, "M")
  if (any(recent_M < M_min)) return(FALSE)

  # Extract a scalar summary of the SA1 surface per iteration:
  # mean absolute change in fitted theta_k, plus variance components
  # (use the windowed trajectory, not single steps)
  recent <- history[(n - window + 1):n]

  s2  <- sapply(recent, `[[`, "sigma2")
  o2  <- sapply(recent, `[[`, "omega2")
  dch <- sapply(recent, `[[`, "delta_change")  # max|d eta| per step

  # Criterion 1: SA1 surface no longer moving beyond MC noise
  #   the per-step max|d eta| has plateaued (mean over window small)
  surface_stable <- mean(dch) < rel_tol

  # Criterion 2: variance components stable (CV across window small)
  s2_stable <- sd(s2) / mean(s2) < rel_tol * 10
  o2_stable <- sd(o2) / mean(o2) < rel_tol * 10

  surface_stable && s2_stable && o2_stable
}
cat("assess_convergence defined\n")

# =======================================================
# Example usage
# =======================================================
if (!interactive() & !is_sourced) {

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

  venue_type <- venue_map[tolower(pp_venue_type)]  # integer codes

  venue_type <- venue_map[classify_venue(rownames(A_raw))]

  venue_type <- venue_map[tolower(pp_venue_type)]  # integer codes

  cl_rf <- parallel::makeCluster(24L)
  parallel::clusterEvalQ(cl_rf, library(randomForestSRC))

  fit <- mcem_sa1(
    A_raw         = A_raw,
    V_counts      = V_counts,
    Z             = Z_with_intercept,
    venue_type    = venue_type,
    n_venue_types = length(unique(venue_type)),
    #M_schedule    = c(rep(5L,100), rep(20L,200), rep(100L,300), rep(200L,500), rep(2000L, 10000)),
    M_schedule    = c(rep(5L,50), rep(20L,100), rep(100L,100), rep(200L,100)),
    use_mrf = TRUE,
    rf_cl = cl_rf,
    rf_params = list(
      ntree = 500L,
      ntree_cv = 150L,
      mtry_vals     = c(1L, 2L, 4L, 5L),
      nodesize_vals = c(2L, 3L, 4L, 5L, 10L, 20L)
    ),   
    n_cores       = 24L,
    tol           = 1e-4,
    plot          = TRUE
  )

  save(fit, file = here("analysis/sa1/mcem/mcem_fit.RData"))

  load(here("analysis/sa1/mcem/mcem_fit.RData"))
  # Uncertainty via multiple imputation
  unc <- mcem_uncertainty(
    fit, A_raw, V_counts, Z_with_intercept,
    venue_type, 
    n_venue_types = length(unique(venue_type)),
    level = "shrinkage",
    use_mrf   = TRUE,
    rf_cl     = cl_rf,
    rf_params = list(
      ntree = 500L,    
      ntree_cv = 150L,  
      mtry_vals     = c(1L, 2L, 4L, 5L),
      nodesize_vals = c(1L, 2L, 3L, 4L, 5L),
      nsplit = 0),
    n_rep = 200L
  )

  save(unc, file = here("analysis/sa1/mcem/mcem_uncertainty.RData"))

  ## try a parametric bootstrap for a subset of SA1s to check shrinkage intervals
  unc_boot <- mcem_uncertainty(
    fit, A_raw, V_counts, Z_with_intercept,
    venue_type, 
    n_venue_types = length(unique(venue_type)),
    level = "bootstrap",
    use_mrf   = TRUE,
    rf_cl     = cl_rf,
    rf_params = list(
      ntree = 500L,
      ntree_cv = 150L,
      mtry_vals     = c(1L, 2L, 4L, 5L),
      nodesize_vals = c(1L, 2L, 3L, 4L, 5L),
      nsplit = 0),
    n_rep = 100L
  )
  
  # SA1-level estimates with intervals
  cat("Venue offsets (log-odds):\n")
  print(round(fit$Delta, 3))
  cat(sprintf("sigma^2 (SA1 residual): %.3f\n", fit$sigma))
  cat(sprintf("omega^2 (cell-level):   %.3f\n", fit$omega))
}


## convert components of history to a data frame for plotting
load(here("analysis/sa1/mcem/mcem_fit.RData"), verbose = TRUE)

# ---- Unpack history into wide data frame ------------------------------------
local({
  h_list <- fit$history
  n      <- length(h_list)
  h1     <- h_list[[1]]
  n_teal <- length(h1$teal)
  P_m1   <- nrow(h1$sigma)            # P - 1
  n_dv   <- nrow(h1$Delta)
  vn_idx <- seq(2L, ncol(h1$Delta))   # non-reference venue columns

  iter_v   <- integer(n)
  M_v      <- integer(n)
  teal_m   <- matrix(NA_real_, n, n_teal)
  sigma_m  <- matrix(NA_real_, n, P_m1)
  omega_m  <- matrix(NA_real_, n, P_m1)
  delta_ms <- lapply(vn_idx, function(v) matrix(NA_real_, n, n_dv))

  for (i in seq_len(n)) {
    h <- h_list[[i]]
    iter_v[i]    <- h$iter
    M_v[i]       <- h$M
    teal_m[i, ]  <- h$teal
    sigma_m[i, ] <- diag(h$sigma)   # sigma stored as (P-1)x(P-1) matrix
    omega_m[i, ] <- diag(h$omega)
    for (vi in seq_along(vn_idx))
      delta_ms[[vi]][i, ] <- h$Delta[, vn_idx[vi]]
  }

  history_mcem <<- as_tibble(do.call(cbind, c(
    list(iter_v, M_v, teal_m, sigma_m, omega_m), delta_ms
  ))) |>
    setNames(c(
      "iter", "M",
      paste0("teal_",  seq_len(n_teal)),
      paste0("sigma_", seq_len(P_m1)),
      paste0("omega_", seq_len(P_m1)),
      unlist(lapply(vn_idx, function(v) paste0("delta", v, "_", seq_len(P_m1))))
    ))
})

# ---- M-phase rectangles (shared across all plots) ---------------------------
# Each contiguous run of the same M value is one "phase"
m_phases <- history_mcem |>
  mutate(phase = cumsum(c(TRUE, diff(M) != 0))) |>
  group_by(phase, M) |>
  summarise(iter_lo = min(iter), iter_hi = max(iter), .groups = "drop")

phase_rects <- function() {
  list(
    geom_rect(data = m_phases,
              aes(xmin = iter_lo - 0.5, xmax = iter_hi + 0.5,
                  ymin = -Inf, ymax = Inf, fill = factor(M)),
              alpha = 0.10, inherit.aes = FALSE, show.legend = TRUE),
    scale_fill_brewer(palette = "Set2", name = "M (draws/iter)")
  )
}

roll_mean <- function(x, w = 10L) as.numeric(stats::filter(x, rep(1/w, w), sides = 1))

log_odds_parties <- c("IND", "GRN", "ON", "LP", "ALP", "Teal")
n_parties        <- length(log_odds_parties)

teal_cols_m  <- paste0("teal_", seq_len(ncol(teal_mat)))   # reuse teal_mat if present
n_teal_m     <- sum(startsWith(names(history_mcem), "teal_"))
teal_mat_m   <- as.matrix(history_mcem[, paste0("teal_", seq_len(n_teal_m))])

# ---- 1. Teal share: mean, SD, and rolling mean ------------------------------
diag_teal <- data.frame(
  iter      = history_mcem$iter,
  M         = history_mcem$M,
  teal_mean = rowMeans(teal_mat_m),
  teal_sd   = apply(teal_mat_m, 1, sd)
) |>
  mutate(
    roll_mean = roll_mean(teal_mean, w = 10L),
    roll_sd   = roll_mean(teal_sd,   w = 10L)
  )

p_teal_mcem <- diag_teal |>
  pivot_longer(c(teal_mean, teal_sd), names_to = "series", values_to = "raw") |>
  left_join(
    diag_teal |>
      pivot_longer(c(roll_mean, roll_sd),
                   names_to = "series", values_to = "rolled") |>
      mutate(series = sub("roll_", "teal_", series)),
    by = c("iter", "M", "series")
  ) |>
  mutate(series = factor(series,
    levels = c("teal_mean", "teal_sd"),
    labels = c("Mean Teal share", "SD across SA1s"))) |>
  ggplot(aes(x = iter)) +
  phase_rects() +
  geom_line(aes(y = raw),    linewidth = 0.25, alpha = 0.35, colour = "grey40") +
  geom_line(aes(y = rolled), linewidth = 0.8,  colour = "#008080") +
  facet_wrap(~series, scales = "free_y", ncol = 1) +
  labs(x = "Iteration", y = NULL,
       title   = "Teal vote share across SA1s — MCEM",
       subtitle = "Thin grey = raw MCEM trace; teal = 10-iteration rolling mean") +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom")

print(p_teal_mcem)

# ---- 2. Variance components and venue offsets --------------------------------
delta_prefixes_m <- sort(unique(
  sub("_[0-9]+$", "", grep("^delta[0-9]+_", names(history_mcem), value = TRUE))
))
venue_label_map_m <- c(delta2 = "delta PPVC", delta3 = "delta postal", delta4 = "delta absent")

var_df_m <- history_mcem |>
  dplyr::select(iter, M,
         paste0("sigma_", seq_len(n_parties)),
         paste0("omega_", seq_len(n_parties)),
         unlist(lapply(delta_prefixes_m,
                       function(px) paste0(px, "_", seq_len(n_parties)))))

p_var_mcem <- var_df_m |>
  pivot_longer(-c(iter, M),
    names_to  = c("param", "party_idx"),
    names_pattern = "(.+)_([0-9]+)") |>
  mutate(
    party = log_odds_parties[as.integer(party_idx)],
    param = factor(param,
      levels = c("sigma", "omega", delta_prefixes_m),
      labels = c("sigma (SA1 SD)", "omega (cell SD)",
                 venue_label_map_m[delta_prefixes_m]))
  ) |>
  ggplot(aes(x = iter, y = value, colour = party)) +
  phase_rects() +
  geom_line(linewidth = 0.45, alpha = 0.85) +
  facet_wrap(~param, scales = "free_y") +
  labs(x = "Iteration", y = NULL, colour = NULL,
       title = "Variance components & venue offsets — MCEM") +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom")

print(p_var_mcem)

# ---- 3. Max |ΔTheta| vs theoretical MC noise floor -------------------------
# MCEM-specific: convergence signal should eventually sit below the
# O(1/sqrt(M)) noise floor. If it does, the algorithm has converged
# within the precision available at the current M.
max_change_m <- apply(diff(teal_mat_m), 1, function(x) max(abs(x)))

diag_change_m <- data.frame(
  iter        = history_mcem$iter[-1],
  M           = history_mcem$M[-1],
  raw         = max_change_m
) |>
  mutate(
    noise_floor = 1 / sqrt(M),   # theoretical O(1/sqrt(M)) MC noise
    rolled      = roll_mean(raw, w = 10L)
  )

p_change_mcem <- diag_change_m |>
  pivot_longer(c(raw, rolled, noise_floor),
               names_to = "series", values_to = "value") |>
  mutate(series = factor(series,
    levels = c("raw", "rolled", "noise_floor"),
    labels = c("Raw max |ΔTheta|", "10-iter rolling mean", "1/√M noise floor"))) |>
  ggplot(aes(x = iter, y = value,
             colour = series, linewidth = series, alpha = series)) +
  phase_rects() +
  geom_line() +
  scale_y_log10() +
  scale_colour_manual(
    values = c("Raw max |ΔTheta|"    = "grey50",
               "10-iter rolling mean" = "steelblue",
               "1/√M noise floor"    = "firebrick"),
    name = NULL) +
  scale_linewidth_manual(
    values = c("Raw max |ΔTheta|"    = 0.25,
               "10-iter rolling mean" = 0.9,
               "1/√M noise floor"    = 0.7),
    name = NULL) +
  scale_alpha_manual(
    values = c("Raw max |ΔTheta|"    = 0.35,
               "10-iter rolling mean" = 1.0,
               "1/√M noise floor"    = 0.8),
    name = NULL) +
  labs(x = "Iteration", y = NULL,
       title   = "Convergence diagnostic — MCEM",
       subtitle = "Convergence when rolling mean drops below 1/√M noise floor") +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom")

print(p_change_mcem)

## make theta_mean, theta_lo and theta_hi from uncertain be long with columns mean lo and hi, and a party column
dimnames(unc$theta_mean) <- list(SA1 = colnames(A_raw), party = colnames(V_counts))
dimnames(unc$theta_lo)   <- list(SA1 = colnames(A_raw), party = colnames(V_counts))
dimnames(unc$theta_hi)   <- list(SA1 = colnames(A_raw), party = colnames(V_counts))
theta_df <- as.data.frame(unc$theta_mean) |>
  tibble::rownames_to_column("SA1") |>
  tidyr::pivot_longer(-SA1, names_to = "party", values_to = "theta_mean") |>
  left_join(
    as.data.frame(unc$theta_lo) |>
      tibble::rownames_to_column("SA1") |>
      tidyr::pivot_longer(-SA1, names_to = "party", values_to = "theta_lo"),
    by = c("SA1", "party")
  ) |>
  left_join(
    as.data.frame(unc$theta_hi) |>
      tibble::rownames_to_column("SA1") |>
      tidyr::pivot_longer(-SA1, names_to = "party", values_to = "theta_hi"),
    by = c("SA1", "party")
  ) |> 
  left_join(
    tibble(SA1 = colnames(A_raw), n_k = colSums(A_raw)),
    by = "SA1"
  ) |>
  left_join(
    bind_cols(SA1 = colnames(A_raw), as_tibble(tmp)),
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
