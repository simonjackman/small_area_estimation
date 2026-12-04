library(volesti)
library(highs)
library(MASS)

set.seed(42)
J <- 10; K <- 50; P <- 4

# --- Problem setup (same as before) ----------------------
A_raw <- matrix(0L, J, K)
for (k in 1:K) {
  n_pp   <- sample(1:3, 1, prob = c(0.5, 0.35, 0.15))
  pp_idx <- sample(1:J, n_pp)
  A_raw[pp_idx, k] <- sample(50:300, n_pp, replace = TRUE)
}
for (j in 1:J) {
  if (sum(A_raw[j,]) == 0) A_raw[j, sample(K,1)] <- 100L
}
n_j <- rowSums(A_raw); n_k <- colSums(A_raw)
A   <- sweep(A_raw, 1, n_j, "/")

Theta_true <- t(apply(matrix(rexp(K*P),K,P), 1, function(x) x/sum(x)))
Y_true     <- A %*% Theta_true
Y <- Y_true + matrix(rnorm(J*P, 0, 0.002), J, P)
Y <- t(apply(Y, 1, function(x) pmax(x,0)/sum(pmax(x,0))))

KP     <- K * P
fwd    <- kronecker(diag(P), A)
simp   <- kronecker(matrix(1,1,P), diag(K))
y_vec  <- as.vector(Y)
ones_k <- rep(1, K)
A_eq   <- rbind(fwd, simp)
b_eq   <- c(y_vec, ones_k)

# --- Null space reparameterisation -----------------------
# Use LP solution as particular solution (better behaved than ginv)
res_lp <- highs_solve(
  L     = rep(0, KP),
  A     = A_eq,
  lhs   = b_eq, rhs = b_eq,
  lower = rep(0, KP), upper = rep(1, KP)
)
x_p <- res_lp$primal_solution
cat("LP particular solution range:", round(range(x_p), 4), "\n")
cat("Equality residual:", 
    round(max(abs(A_eq %*% x_p - b_eq)), 8), "\n")

# Null space via SVD
svd_Aeq  <- svd(A_eq)
null_idx <- which(svd_Aeq$d < 1e-10)
if (length(null_idx) == 0) {
  # take directions with smallest singular values
  null_idx <- tail(seq_along(svd_Aeq$d), KP - nrow(A_eq))
}
N_null  <- svd_Aeq$v[, null_idx, drop = FALSE]
d_null  <- ncol(N_null)
cat("Null space dimension:", d_null, "\n\n")

# z-space box constraints: 0 <= x_p + N_null z <= 1
# => -N_null z <= x_p       (lower box)
#     N_null z <= 1 - x_p   (upper box)
A_z <- rbind( N_null, -N_null)
b_z <- c(1 - x_p,    x_p)

# Check that z=0 (corresponding to x_p) satisfies constraints
slack_at_zero <- b_z - A_z %*% rep(0, d_null)
cat("Slack at z=0 (min):", round(min(slack_at_zero), 6), "\n")
# If min slack > 0, z=0 is interior

# If x_p has values at 0 or 1, z=0 is on the boundary.
# Perturb: find z* that moves x_p toward (0.5,...,0.5)
target  <- rep(0.5, KP) - x_p          # direction toward centre
z_target <- as.vector(MASS::ginv(N_null) %*% target)

# Scale z_target to be feasible: find max step size
pos_d   <- which(A_z %*% z_target > 0)
if (length(pos_d) > 0) {
  t_max <- min(b_z[pos_d] / (A_z %*% z_target)[pos_d])
} else {
  t_max <- 1
}
z0 <- 0.3 * t_max * z_target   # take 30% of the way to boundary

# Verify z0 is interior
slack_z0 <- b_z - A_z %*% z0
cat("Slack at z0 (min):", round(min(slack_z0), 6),
    " -- should be > 0\n")

x0 <- x_p + N_null %*% z0
cat("x0 range:", round(range(x0), 4), "\n")
cat("x0 equality residual:", 
    round(max(abs(A_eq %*% x0 - b_eq)), 8), "\n\n")

# --- Create z-space polytope and find inner ball ---------
P_z  <- Hpolytope(A = A_z, b = b_z)

# Use volesti's inner_ball to find guaranteed interior point
cat("Finding inner ball...\n")
ib   <- inner_ball(P_z)
z_ib <- ib[1:d_null]
r_ib <- ib[d_null + 1]
cat("Inner ball radius:", round(r_ib, 6), "\n")

if (r_ib <= 0) {
  cat("WARNING: inner ball radius <= 0, using z0 instead\n")
  z_start <- z0
} else {
  z_start <- z_ib
  cat("Using inner ball center as starting point\n")
}

# Final check
slack_start <- b_z - A_z %*% z_start
cat("Min slack at starting point:", 
    round(min(slack_start), 8), "\n\n")

# --- Run volesti ----------------------------------------
n_samples  <- 1000
walk_types <- c("CDHR", "RDHR", "BaW")
results    <- list()

for (walk in walk_types) {
  cat(sprintf("Running %s... ", walk))
  t0 <- proc.time()
  
  tryCatch({
    r_baw <- 0.1 * r_ib   # 10% of inradius - adjust downward if needed

    samps_z <- sample_points(
      P_z,
      n           = n_samples,
      random_walk = list(
        walk           = walk,
        walk_length    = 500,
        starting_point = z_start,
        radius         = r_baw
      ),
      distribution = list(density = "uniform")
    )
    
    elapsed <- (proc.time() - t0)["elapsed"]
    
    # Back-transform: x = x_p + N_null %*% z
    n_s       <- ncol(samps_z)
    fwd_resid <- numeric(n_s)
    simp_viol <- numeric(n_s)
    Theta_arr <- array(0, c(n_s, K, P))
    
    for (s in 1:n_s) {
      x_s       <- x_p + N_null %*% samps_z[, s]
      Theta_s   <- matrix(x_s, K, P)
      Theta_arr[s,,]  <- Theta_s
      fwd_resid[s]    <- max(abs(A %*% Theta_s - Y))
      simp_viol[s]    <- max(abs(rowSums(Theta_s) - 1))
    }
    
    spread <- apply(Theta_arr[,,1], 2, function(x) diff(range(x)))
    
    results[[walk]] <- list(
      elapsed   = elapsed,
      fwd_resid = fwd_resid,
      simp_viol = simp_viol,
      spread    = spread,
      Theta_arr = Theta_arr
    )
    
    cat(sprintf(
      "%.2fs | Fwd resid: %.2e | Simplex viol: %.2e | Spread: %.3f\n",
      elapsed, max(fwd_resid), max(simp_viol), mean(spread)
    ))
    
  }, error = function(e) cat("ERROR:", e$message, "\n"))
}

# --- Compare with PRAE -----------------------------------
B_mat      <- t(sweep(A_raw, 2, n_k, "/"))
Theta_prae <- B_mat %*% Y
cat("\nPRAE fwd residual:", 
    round(max(abs(A %*% Theta_prae - Y)), 4), "\n")

# --- Summary and plot ------------------------------------
if (length(results) > 0) {
  cat("\n--- Summary ---\n")
  cat(sprintf("%-8s %8s %12s %12s %10s\n",
              "Walk","Time(s)","MaxFwdResid","MaxSimpViol","MeanSpread"))
  for (walk in names(results)) {
    r <- results[[walk]]
    cat(sprintf("%-8s %8.2f %12.2e %12.2e %10.3f\n",
                walk, r$elapsed, max(r$fwd_resid),
                max(r$simp_viol), mean(r$spread)))
  }
  
  # Plot feasible set vs PRAE vs truth for party 1
  best  <- names(results)[1]
  Ts    <- results[[best]]$Theta_arr
  p_idx <- 1
  
  sa1_show <- order(Theta_prae[,p_idx])[round(seq(1,K,length.out=6))]
  
  par(mfrow = c(2,3), mar = c(4,4,3,1))
  for (k_show in sa1_show) {
    hist(Ts[, k_show, p_idx], breaks = 30, freq = FALSE,
         col = "steelblue", border = "white",
         main = sprintf("SA1 %d (n_k=%d)", k_show, n_k[k_show]),
         xlab = sprintf("Party %d vote share", p_idx),
         xlim = c(0,1))
    abline(v = Theta_prae[k_show, p_idx], col="red",      lwd=2, lty=2)
    abline(v = Theta_true[k_show, p_idx], col="darkgreen", lwd=2)
    legend("topright", legend=c("PRAE","True"),
           col=c("red","darkgreen"), lty=c(2,1), lwd=2, cex=0.7)
  }
  par(mfrow=c(1,1))
}

# Extrapolate to Wentworth scale
# Toy:      d_null = 110, K=50,  P=4,  ESS ratio = 0.759 (CDHR)
# Wentworth: d_null ~ KP - JP - K = 433*7 - 63*7 - 433 = 2584

# Time per sample scales roughly as O(d_null) for CDHR
# (one coordinate chosen at random, two LP-like bound computations)
# So Wentworth will be roughly 2584/110 ~ 23x slower per sample

cat("Toy problem timing:\n")
cat("  CDHR time for 1000 samples:", 
    round(results[["CDHR"]]$elapsed, 2), "s\n")
cat("  Time per sample:", 
    round(results[["CDHR"]]$elapsed / 1000, 4), "s\n\n")

cat("Wentworth extrapolation (rough):\n")
d_wentworth <- 433*7 - 63*7 - 433
scale_factor <- d_wentworth / d_null
cat("  Null space dimension:", d_wentworth, "\n")
cat("  Scale factor:", round(scale_factor, 1), "x\n")
cat("  Estimated time per sample:", 
    round(results[["CDHR"]]$elapsed / 1000 * scale_factor, 3), "s\n")
cat("  Estimated time for 1000 samples:", 
    round(results[["CDHR"]]$elapsed * scale_factor / 60, 1), "min\n")
cat("  Estimated time for 4000 samples:", 
    round(results[["CDHR"]]$elapsed * scale_factor * 4 / 60, 1), "min\n")


library(coda)      # for effectiveSize, autocorr
library(posterior) # for ess_bulk, ess_tail, rhat if available

# -------------------------------------------------------
# Mixing diagnostics for hit-and-run samples
# Focus on a small set of representative parameters
# -------------------------------------------------------

check_mixing <- function(results, walk, K, P, 
                          n_sa1 = 6, p_idx = 1) {
  
  if (is.null(results[[walk]])) {
    cat("No results for", walk, "\n"); return(invisible(NULL))
  }
  
  Ts    <- results[[walk]]$Theta_arr   # n_samples x K x P
  n_s   <- dim(Ts)[1]
  
  # Select representative SA1s
  sa1_show <- round(seq(1, K, length.out = n_sa1))
  
  cat("\n======================================\n")
  cat("Mixing diagnostics:", walk, "\n")
  cat("======================================\n")
  

  # --- 1. Autocorrelation at lags 1, 5, 10, 20 ----------
  cat("\nAutocorrelation (party", p_idx, "):\n")
  cat(sprintf("%-8s %8s %8s %8s %8s\n",
              "SA1", "lag1", "lag5", "lag10", "lag20"))
  
  ess_vals <- numeric(n_sa1)
  
  for (i in seq_along(sa1_show)) {
    k_show  <- sa1_show[i]
    chain   <- Ts[, k_show, p_idx]
    
    # Autocorrelation
    ac <- acf(chain, lag.max = 20, plot = FALSE)$acf[,,1]
    
    # Effective sample size
    ess_k <- coda::effectiveSize(coda::as.mcmc(chain))
    ess_vals[i] <- ess_k
    
    cat(sprintf("%-8d %8.3f %8.3f %8.3f %8.3f  ESS=%.0f\n",
                k_show, ac[2], ac[6], ac[11], ac[21], ess_k))
  }
  
  cat(sprintf("\nMean ESS across shown SA1s: %.1f / %d samples\n",
              mean(ess_vals), n_s))
  cat(sprintf("Mean ESS ratio: %.3f\n", mean(ess_vals)/n_s))
  
  # --- 2. Trace plots -----------------------------------
  par(mfrow = c(n_sa1, 1), mar = c(2, 4, 1, 1),
      oma  = c(3, 0, 3, 0))
  
  for (i in seq_along(sa1_show)) {
    k_show <- sa1_show[i]
    chain  <- Ts[, k_show, p_idx]
    
    plot(chain, type = "l", col = "steelblue",
         ylab = sprintf("SA1 %d", k_show),
         xlab = "", las = 1,
         ylim = c(0, 1))
    abline(h = mean(chain), col = "red", lty = 2)
  }
  mtext("Iteration", side = 1, outer = TRUE, line = 1)
  mtext(sprintf("Trace plots: %s (party %d)", walk, p_idx),
        side = 3, outer = TRUE, line = 1, cex = 1.2)
  
  par(mfrow = c(1,1), mar = c(5,4,4,2), oma = c(0,0,0,0))
  
  # --- 3. ACF plots -------------------------------------
  par(mfrow = c(2, 3), mar = c(4, 4, 3, 1))
  for (i in seq_along(sa1_show)) {
    k_show <- sa1_show[i]
    chain  <- Ts[, k_show, p_idx]
    acf(chain, lag.max = 50,
        main = sprintf("ACF: SA1 %d", k_show),
        col  = "steelblue")
  }
  par(mfrow = c(1,1))
  
  # --- 4. Running mean plot (stationarity check) --------
  par(mfrow = c(2, 3), mar = c(4, 4, 3, 1))
  for (i in seq_along(sa1_show)) {
    k_show  <- sa1_show[i]
    chain   <- Ts[, k_show, p_idx]
    run_mean <- cumsum(chain) / seq_along(chain)
    
    plot(run_mean, type = "l", col = "steelblue",
         ylim = range(run_mean) + c(-0.05, 0.05),
         main = sprintf("Running mean: SA1 %d", k_show),
         xlab = "Iteration", ylab = "Mean",
         las  = 1)
    abline(h = tail(run_mean, 1), col = "red", lty = 2)
  }
  par(mfrow = c(1,1))
  
  # --- 5. Geweke convergence diagnostic -----------------
  cat("\nGeweke z-scores (|z| > 2 suggests non-stationarity):\n")
  cat(sprintf("%-8s %10s\n", "SA1", "Geweke-z"))
  for (i in seq_along(sa1_show)) {
    k_show <- sa1_show[i]
    chain  <- coda::as.mcmc(Ts[, k_show, p_idx])
    gz     <- tryCatch(
      coda::geweke.diag(chain)$z,
      error = function(e) NA
    )
    cat(sprintf("%-8d %10.3f\n", k_show, gz))
  }
  
  invisible(list(ess = ess_vals, sa1 = sa1_show))
}

# --- Run diagnostics for each walk ----------------------
for (walk in names(results)) {
  diag <- check_mixing(results, walk, K, P)
}

# --- Cross-walk comparison of ESS -----------------------
cat("\n\n=== ESS comparison across walks ===\n")
cat(sprintf("%-8s %10s %10s %10s\n",
            "Walk", "Min ESS", "Mean ESS", "ESS/n"))

for (walk in names(results)) {
  if (is.null(results[[walk]])) next
  Ts  <- results[[walk]]$Theta_arr
  n_s <- dim(Ts)[1]
  
  # Compute ESS for all K SA1s, party 1
  ess_all <- sapply(1:K, function(k) {
    coda::effectiveSize(coda::as.mcmc(Ts[, k, 1]))
  })
  
  cat(sprintf("%-8s %10.1f %10.1f %10.3f\n",
              walk,
              min(ess_all),
              mean(ess_all),
              mean(ess_all) / n_s))
}

# --- Suggest walk_length adjustment ----------------------
cat("\n=== Walk length recommendation ===\n")
for (walk in names(results)) {
  if (is.null(results[[walk]])) next
  Ts  <- results[[walk]]$Theta_arr
  n_s <- dim(Ts)[1]
  
  # Integrated autocorrelation time for first SA1
  chain <- Ts[, 1, 1]
  ac    <- acf(chain, lag.max = 200, plot = FALSE)$acf[,,1]
  
  # IAT estimate: 1 + 2 * sum of autocorrelations
  # Truncate at first negative autocorrelation
  first_neg <- which(ac < 0)[1]
  if (is.na(first_neg)) first_neg <- length(ac)
  iat <- 1 + 2 * sum(ac[2:first_neg])
  
  cat(sprintf("%s: IAT estimate = %.1f, recommend walk_length >= %.0f\n",
              walk, iat, ceiling(iat)))
}


