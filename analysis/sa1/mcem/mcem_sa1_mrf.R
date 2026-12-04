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

# this version uses MultiVariateRandomForests in the M-step to fit the SA1 regression, allowing for non-linear covariate effects and interactions. The M-step is implemented in my_m2_step().

library(here)
library(tidyverse)

library(nnet)        # multinom for M-step regression
library(MASS)
library(parallel)
library(abind)
library(fst)

is_sourced <- any(vapply(sys.calls(),
                         function(x) deparse(x[[1L]])[1L] %in% c("source", "sys.source"),
                         logical(1L)))
print(is_sourced)

# Source the Burnside sampler for the constrained E-step
# (provides lumped_burnside_c via compiled .so)
dyn.load(here("analysis/sa1/SamplingTables/burnside_contingency.so"))

load(here("data/t_wentworth_mat_adjusted.RData"), verbose = TRUE)
n_k <- colSums(A_raw)

# =======================================================
# Helper functions
cat("Defining helper functions...\n")
# =======================================================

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

  for (m in seq_len(M)) {
    Xi <- LearnBayes::rmnorm(n=n_active,varcov=omega)
    # Draw cell-level log-odds with within-SA1 noise xi ~ N(0, omega^2)
    Eta_jk   <- pmin(pmax(Eta_jk_mean + Xi, -30), 30)
    Theta_jk <- softmax_rows(Eta_jk)      # n_active x P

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
                  venue_type, n_venue_types, P) {
  require(mgcv)
  K <- nrow(y_kp); Q <- ncol(Z)
  n_k <- rowSums(y_kp)

  # ---- Update gamma (SA1 regression) via weighted MNL ----
  # loop over P-1 log-odds, fit separate weighted logistic regressions for each vs reference
  # weights are n_k
  props <- y_kp / rowSums(y_kp)
  logodds <- t(apply(props, 1, logit_from_theta))
  Eta_k_hat <- matrix(NA, nrow = K, ncol = P - 1)   # K x (P-1) fitted linear predictor
  e <- matrix(NA, nrow = K, ncol = P - 1)            # residuals for sigma^2 update

  # Build covariate data frame and formula from Z columns 2..ncol(Z)
  z_cols  <- paste0("Z", seq_len(ncol(Z) - 1))
  df_covs <- setNames(as.data.frame(Z[, -1, drop = FALSE]), z_cols)
  gam_formula <- as.formula(
    paste("y ~", paste(sprintf("s(%s, k = 3)", z_cols), collapse = " + "))
  )

  for (p in seq_len(P - 1)) {
    df_gam      <- cbind(y = logodds[, p], df_covs, n_k = n_k)
    m           <- gam(gam_formula, data = df_gam, weights = n_k,
                       family = gaussian(), select = TRUE)
    Eta_k_hat[, p] <- predict(m, newdata = df_gam, type = "link")
    e[, p]         <- residuals(m, type = "response")
  }

  ## sigma2
  sigma <- cov.wt(e, wt = n_k, method = "ML")$cov
  #cat("Estimated sigma matrix:\n")
  #print(sigma)
  #cat("\n")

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
    Eta_k = Eta_k_hat,
    Delta = Delta,
    sigma = sigma,
    omega = omega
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
                     verbose       = TRUE) {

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
  Theta_k <- B_mat %*% Y
  Theta_k <- pmax(Theta_k, 1e-4); Theta_k <- Theta_k / rowSums(Theta_k)

  Eta_k  <- t(apply(Theta_k, 1, logit_from_theta))   # K x (P-1)
  Delta  <- matrix(0, P - 1, n_venue_types)
  sigma <- diag(1.5, P - 1)
  omega <- diag(0.7, P - 1)

  history <- list()
  n_iter  <- length(M_schedule)

  for (iter in seq_len(n_iter)) {
    M <- M_schedule[iter]

    # ---- E-step -------------------------------------------
    e <- estep(A_raw, V_counts, Eta_k, Delta, venue_type,
               omega, M = M, cl = cl)

    # ---- M-step -------------------------------------------
    #m <- mstep(e$y_kp, Z, e$cell_records, A_raw, V_counts,
    #           venue_type, n_venue_types, P)

    # --- my M-step with GAMs and separate venue offsets ---
    m <- my_m2_step(e$y_kp, Z, e$cell_records, A_raw, V_counts,
                    venue_type, n_venue_types, P)
    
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
    Theta_change <- max(abs(Theta_k - Theta_k_old))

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
      
      cat('diag(sigma)\n')
      print(diag(sigma))
      cat("\n")

      cat('diag(omega)\n')
      print(diag(omega))
      cat("\n\n")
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
#
# Point estimates from MCEM are the posterior mode of the marginal
# likelihood. For uncertainty, two options:
#   (a) Louis's method: observed information from the E-step
#   (b) Multiple imputation: draw complete datasets from the final
#       E-step distribution, refit, pool via Rubin's rules
# Option (b) is simpler and captures the constraint-induced uncertainty.

mcem_uncertainty <- function(mcem_fit, A_raw, V_counts, Z,
                             venue_type, n_venue_types,
                             n_impute = 50L, n_cores = 4L) {
  J <- nrow(A_raw); K <- ncol(A_raw); P <- ncol(V_counts)

  Eta_k  <- mcem_fit$Eta_k
  Delta  <- mcem_fit$Delta
  omega  <- mcem_fit$omega

  # For each imputation, draw one feasible table set, refit regression,
  # store fitted Theta_k
  Theta_imp <- array(0, c(n_impute, K, P))

  for (b in seq_len(n_impute)) {
    e <- estep(A_raw, V_counts, Eta_k, Delta, venue_type,
               omega, M = 1L, cl = cl)
    m <- mstep(e$y_kp, Z, e$cell_records, A_raw, V_counts,
               venue_type, n_venue_types, P)
    Theta_imp[b, , ] <- softmax_rows(m$Eta_k)
  }

  # Pool: posterior mean and 95% interval across imputations
  theta_mean <- apply(Theta_imp, c(2, 3), mean)
  theta_lo   <- apply(Theta_imp, c(2, 3), quantile, 0.025)
  theta_hi   <- apply(Theta_imp, c(2, 3), quantile, 0.975)

  list(
    draws      = Theta_imp,
    theta_mean = theta_mean,
    theta_lo   = theta_lo,
    theta_hi   = theta_hi
  )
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
  Z_with_intercept <- cbind(1, scale(tmp[, c("sa1_professional")]))

  venue_type <- venue_map[tolower(pp_venue_type)]  # integer codes

  venue_type <- venue_map[classify_venue(rownames(A_raw))]

  venue_type <- venue_map[tolower(pp_venue_type)]  # integer codes

  fit <- mcem_sa1(
    A_raw         = A_raw,
    V_counts      = V_counts,
    Z             = Z_with_intercept,
    venue_type    = venue_type,
    n_venue_types = length(unique(venue_type)),
    #M_schedule    = c(rep(5L,100), rep(20L,200), rep(100L,300), rep(200L,500), rep(2000L, 10000)),
    M_schedule    = c(rep(5L,100), rep(20L,200), rep(100L,300), rep(200L,500)),
    n_cores       = 24L,
    tol           = 1e-4
  )

  save(fit, file = here("analysis/sa1/mcem/mcem_fit.RData"))

  q()

  # Uncertainty via multiple imputation
  unc <- mcem_uncertainty(
    fit, A_raw, V_counts, Z_with_intercept,
    venue_type, n_venue_types = length(unique(venue_type)),
    n_impute = 100L, n_cores = 24L
  )

  # SA1-level estimates with intervals
  cat("Venue offsets (log-odds):\n")
  print(round(fit$Delta, 3))
  cat(sprintf("sigma^2 (SA1 residual): %.3f\n", fit$sigma2))
  cat(sprintf("omega^2 (cell-level):   %.3f\n", fit$omega2))
}


## convert components of history to a data frame for plotting
if(!interactive() & !is_sourced) {
load(here("analysis/sa1/mcem/mcem_fit.RData"))
history_df <- bind_rows(
  lapply(fit$history, function(h) {
    tibble(
      iter = h$iter,
      M = h$M,
      !!!setNames(as.list(h$teal), paste0("teal_", seq_along(h$teal))),
      !!!setNames(as.list(h$sigma), paste0("sigma_", seq_along(h$sigma))),
      !!!setNames(as.list(h$omega), paste0("omega_", seq_along(h$omega))),
      !!!setNames(as.list(h$Delta[, 2]), paste0("delta2_", seq_len(nrow(h$Delta)))),  # venue type 2 (ppvc)
      !!!setNames(as.list(h$Delta[, 3]), paste0("delta3_", seq_len(nrow(h$Delta))))
    )
  }
)
)
}
  