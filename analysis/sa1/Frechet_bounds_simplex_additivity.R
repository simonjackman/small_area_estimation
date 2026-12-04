# Frechet_bounds_simplex_additivity.R
#
# Computes simplex-constrained Frechet bounds on SA1-level vote shares
# under the ADDITIVITY constraint (NOT the forward equation).
#
# Key difference from the forward equation version:
#   Forward equation: variables are Theta (K x P), same share at all j
#                     Constraint: A_star %*% Theta = Y  [global, JP eqs]
#
#   Additivity:       variables are theta_{jkp} (cell-level, free across j)
#                     Constraint: sum_k A[j,k]*theta_{jkp} = Y[j,p]  [local, per j]
#
# The SA1-level share is the routing-weighted average:
#   theta_{kp} = sum_j B[k,j] * theta_{jkp}
#
# Critical decomposition: since additivity constraints at different
# polling places j are independent, the global LP decomposes into
# J small local LPs (one per polling place). For each (k,p,j):
#   min/max theta_{jkp} s.t. local additivity + simplex at j
# Then: L*_{kp} = sum_j B[k,j] * L_{jkp}
#        U*_{kp} = sum_j B[k,j] * U_{jkp}
#
# This is far more efficient than the global J*K*P LP.

library(tidyverse)
library(here)
library(furrr)
library(highs)
library(Matrix)

load(here("data/t_wentworth_mat_adjusted.RData"), verbose = TRUE)

# -------------------------------------------------------
# Derived quantities
# -------------------------------------------------------
n_j   <- rowSums(A_raw)
n_k   <- colSums(A_raw)
A_star <- sweep(A_raw, 1, n_j, "/")    # row-normalised J x K
B_mat  <- t(sweep(A_raw, 2, n_k, "/")) # K x J reverse allocation
Y      <- sweep(V_counts, 1, n_j, "/") # J x P vote shares

# -------------------------------------------------------
# Local LP: bounds on theta_{jkp} at a single polling place j
#
# Variables: theta_{jk'p'} for k' active at j, all p'
#            stored as |K_j| x P matrix, col-major vector
#
# Constraints:
#   Additivity: sum_{k'} A[j,k'] * theta_{jk'p'} = Y[j,p'] for all p'
#   Simplex:    sum_{p'} theta_{jk'p'} = 1  for all active k'
#   Box:        0 <= theta_{jk'p'} <= 1
#
# Objective: min/max theta_{jkp} for a specific (k, p)
#            where k is in the active set K_j
# -------------------------------------------------------
local_bounds_pp <- function(j, A_star, Y, P) {
  # Returns a |K_j| x P x 2 array of [lower, upper] bounds
  # for each active SA1 at polling place j

  J <- nrow(A_star); K <- ncol(A_star)
  active_k   <- which(A_star[j, ] > 0)
  n_active   <- length(active_k)

  if (n_active == 0) return(NULL)

  a_j    <- A_star[j, active_k]       # |K_j| allocations at j
  y_j    <- Y[j, ]                    # P vote shares at j
  n_vars <- n_active * P              # total variables

  # Constraint 1: additivity
  # For each p': sum_{i} a_j[i] * theta_{ji,p'} = Y[j,p']
  # In vec form (col-major, i varies fastest):
  # (I_P kron a_j') vec(Theta_j) = y_j
  fwd_loc <- kronecker(diag(P), matrix(a_j, 1, n_active))  # P x n_vars

  # Constraint 2: simplex
  # For each active SA1 i: sum_{p'} theta_{ji,p'} = 1
  # (1_P' kron I_{n_active}) vec(Theta_j) = 1_{n_active}
  simp_loc <- kronecker(matrix(1, 1, P), diag(n_active))   # n_active x n_vars

  A_con <- rbind(fwd_loc, simp_loc)
  lhs   <- c(y_j, rep(1, n_active))
  rhs   <- lhs
  lower <- rep(0, n_vars)
  upper <- rep(1, n_vars)

  # For each (i, p): index in vec(Theta_j) is i + n_active*(p-1)
  # where i is 1-indexed position in active_k
  bounds_local <- array(NA_real_, dim = c(n_active, P, 2),
                        dimnames = list(NULL, NULL, c("lower","upper")))

  for (i in seq_len(n_active)) {
    for (p in seq_len(P)) {
      idx      <- i + n_active * (p - 1)  # col-major index
      obj      <- rep(0, n_vars)

      # Lower bound
      obj[idx] <- 1
      res_lb   <- highs_solve(
        L = obj, A = A_con, lhs = lhs, rhs = rhs,
        lower = lower, upper = upper
      )

      # Upper bound
      obj[idx] <- -1
      res_ub   <- highs_solve(
        L = obj, A = A_con, lhs = lhs, rhs = rhs,
        lower = lower, upper = upper
      )

      if (res_lb$info$primal_solution_status == "Feasible")
        bounds_local[i, p, "lower"] <-
          res_lb$info$objective_function_value
      if (res_ub$info$primal_solution_status == "Feasible")
        bounds_local[i, p, "upper"] <-
          -res_ub$info$objective_function_value
    }
  }

  list(
    j        = j,
    active_k = active_k,
    bounds   = bounds_local   # n_active x P x 2
  )
}

# -------------------------------------------------------
# Main function: simplex-constrained Frechet bounds
# under additivity (not forward equation)
# -------------------------------------------------------
frechet_bounds_simplex_additivity <- function(A_star, V_counts,
                                               B_mat,
                                               tol       = 1e-8,
                                               n_workers = parallelly::availableCores()) {
  J  <- nrow(A_star); K <- ncol(A_star); P <- ncol(V_counts)
  n_j <- rowSums(V_counts)
  Y   <- sweep(V_counts, 1, n_j, "/")

  cat("Computing simplex-constrained Frechet bounds (additivity)\n")
  cat(sprintf("  J=%d polling places, K=%d SA1s, P=%d parties\n", J, K, P))
  cat(sprintf("  Decomposed into %d local LPs (one per polling place)\n", J))
  cat(sprintf("  Each local LP: ~%d variables, %d constraints\n",
              round(mean(rowSums(A_star > 0))) * P,
              P + round(mean(rowSums(A_star > 0)))))
  cat(sprintf("  Running on %d workers...\n\n", n_workers))

  # ---- Run local LPs in parallel over polling places ---
  plan(multisession, workers = n_workers)

  local_results <- furrr::future_map(
    seq_len(J),
    function(j) local_bounds_pp(j, A_star, Y, P),
    .options = furrr_options(seed = TRUE),
    .progress = TRUE
  )

  plan(sequential)

  # ---- Aggregate: theta_{kp} = sum_j B[k,j] * theta_{jkp} ---
  # L*_{kp} = sum_j B[k,j] * L_{jkp}
  # U*_{kp} = sum_j B[k,j] * U_{jkp}
  # where L_{jkp} = 0 if SA1 k not active at j

  L_star <- matrix(0, K, P)   # accumulate lower bounds
  U_star <- matrix(0, K, P)   # accumulate upper bounds

  for (j in seq_len(J)) {
    res_j <- local_results[[j]]
    if (is.null(res_j)) next

    active_k <- res_j$active_k
    bounds_j <- res_j$bounds    # n_active x P x 2

    for (ii in seq_along(active_k)) {
      k    <- active_k[ii]
      b_kj <- B_mat[k, j]       # routing weight B_{kj}

      L_star[k, ] <- L_star[k, ] + b_kj * bounds_j[ii, , "lower"]
      U_star[k, ] <- U_star[k, ] + b_kj * bounds_j[ii, , "upper"]
    }
  }

  # ---- Build output data frame -------------------------
  party_names <- colnames(V_counts)
  bounds_df <- expand.grid(
    sa1   = seq_len(K),
    party = factor(party_names, levels = party_names),
    KEEP.OUT.ATTRS = FALSE
  ) |>
    as_tibble() |>
    mutate(
      n_k    = colSums(A_raw)[sa1],
      lower  = as.vector(L_star),
      upper  = as.vector(U_star),
      width  = upper - lower
    )

  # ---- Add PRAE for comparison -------------------------
  Theta_prae <- B_mat %*% Y   # K x P
  bounds_df <- bounds_df |>
    mutate(prae = as.vector(Theta_prae))

  # ---- Verify PRAE within bounds -----------------------
  bounds_df <- bounds_df |>
    mutate(prae_in = prae >= lower - tol & prae <= upper + tol)

  # ---- Summary -----------------------------------------
  cat("\nSimplex-constrained Frechet bound width (additivity) by party:\n")
  cat(sprintf("%-10s %8s %8s %8s %8s  %s\n",
              "Party","mean","median","min","max","PRAE in bounds"))
  for (p in seq_len(P)) {
    d <- bounds_df |> filter(party == party_names[p])
    cat(sprintf("%-10s %8.3f %8.3f %8.3f %8.3f  %.1f%%\n",
                party_names[p],
                mean(d$width, na.rm=TRUE),
                median(d$width, na.rm=TRUE),
                min(d$width, na.rm=TRUE),
                max(d$width, na.rm=TRUE),
                100*mean(d$prae_in, na.rm=TRUE)))
  }

  # ---- Compare with closed-form party-by-party bounds --
  cat("\n--- Comparison: party-by-party (S1) vs simplex-constrained (S2) ---\n")
  cat(sprintf("%-10s %12s %12s %12s\n",
              "Party","Mean S1 width","Mean S2 width","Tightening"))

  # Party-by-party bounds (closed form, no simplex coupling)
  L1 <- matrix(0, K, P); U1 <- matrix(1, K, P)
  for (k in seq_len(K)) {
    active_j <- which(A_star[,k] > tol)
    if (length(active_j) == 0) next
    for (p in seq_len(P)) {
      a_k <- A_star[active_j, k]
      y_p <- Y[active_j, p]
      L1[k,p] <- max(0,   max((y_p - (1-a_k)) / a_k))
      U1[k,p] <- min(1,   min( y_p / a_k))
    }
  }

  for (p in seq_len(P)) {
    w1 <- mean(U1[,p] - L1[,p])
    w2 <- mean(bounds_df$width[bounds_df$party == party_names[p]],
               na.rm=TRUE)
    cat(sprintf("%-10s %12.3f %12.3f %12.3f\n",
                party_names[p], w1, w2, w1-w2))
  }

  invisible(bounds_df)
}

# -------------------------------------------------------
# Run
# -------------------------------------------------------
bounds <- frechet_bounds_simplex_additivity(
  A_star    = A_star,
  V_counts  = V_counts,
  B_mat     = B_mat,
  n_workers = parallelly::availableCores()
)

bounds <- bounds |>
  mutate(sa1 = dimnames(A_raw)[[2]][sa1])

# Save results
saveRDS(bounds, here("data/2025/wentworth/frechet_bounds_additivity.rds"))
