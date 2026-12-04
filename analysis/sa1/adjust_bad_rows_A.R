# adjust bad rows of A only

library(tidyverse)
library(here)
library(lpSolve)

load(here("data/t_wentworth_mat.RData"))

A_votes <- sa1_wentworth |> 
  select(SA1,pp_nm,votes) |> 
  pivot_wider(names_from = SA1, values_from = votes, values_fill = 0) |>
  select(-pp_nm) |> 
  as.matrix()

A_raw <- A_votes 
rownames(A_raw) <- A_dat$pp_nm

V_counts <- y |>
  select(IND,GRN,ON,LP,ALP,Teal,INF) |> 
  as.matrix()
n_j_V <- rowSums(V_counts)

Y   <- sweep(V_counts, 1, rowSums(V_counts), "/")  # shares, J x P

delta <- rowSums(A_raw) - n_j_V
bad_rows <- which(abs(delta) > 0)

preprocess_allocation_v3 <- function(A_raw, V_counts,
                                      bad_rows,
                                      tol = 1e-6) {
  
  J  <- nrow(A_raw); K <- ncol(A_raw); P <- ncol(V_counts)
  KP <- K * P
  good_rows <- setdiff(1:J, bad_rows)
  n_bad     <- length(bad_rows)
  
  # Authoritative polling place totals from vote counts
  n_j_V <- rowSums(V_counts)   # from results data
  n_j_A <- rowSums(A_raw)      # from allocation matrix
  
  # Row sum discrepancy
  delta_j <- n_j_V - n_j_A    # target adjustment to row sums
  
  cat("Row sum discrepancies at bad rows:\n")
  disc_df <- data.frame(
    polling_place = rownames(A_raw)[bad_rows],
    n_j_A         = n_j_A[bad_rows],
    n_j_V         = n_j_V[bad_rows],
    delta         = delta_j[bad_rows]
  )
  print(disc_df)
  cat("\n")
  
  n_f       <- n_bad * P
  n_vars_full <- KP + 2 * n_f
  obj <- c(rep(0, KP), rep(1, n_f), rep(1, n_f))
  
  # --- Constraint 1: forward model at GOOD rows ---
  A_good <- A_raw[good_rows, , drop=FALSE]
  V_good <- V_counts[good_rows, , drop=FALSE]
  
  fwd_good <- Matrix::kronecker(
    Matrix::Diagonal(P),
    Matrix::Matrix(A_good, sparse=TRUE))
  
  fwd_good_full <- cbind(
    fwd_good,
    Matrix::Matrix(0, nrow(fwd_good), 2*n_f, sparse=TRUE))
  
  lhs_good <- as.vector(V_good)
  rhs_good <- lhs_good
  
  # --- Constraint 2: forward model at BAD rows ---
  A_bad <- A_raw[bad_rows, , drop=FALSE]
  V_bad <- V_counts[bad_rows, , drop=FALSE]
  
  fwd_bad <- Matrix::kronecker(
    Matrix::Diagonal(P),
    Matrix::Matrix(A_bad, sparse=TRUE))
  
  I_f <- Matrix::Diagonal(n_f)
  fwd_bad_full <- cbind(fwd_bad, I_f, -I_f)
  
  lhs_bad <- as.vector(V_bad)
  rhs_bad <- lhs_bad
  
  # --- Constraint 3: simplex ---
  simplex <- Matrix::kronecker(
    Matrix::Matrix(t(rep(1,P)), sparse=TRUE),
    Matrix::Diagonal(K))
  
  simplex_full <- cbind(
    simplex,
    Matrix::Matrix(0, K, 2*n_f, sparse=TRUE))
  
  lhs_simp <- rep(1, K)
  rhs_simp <- rep(1, K)
  
  # --- Stack and solve LP ---
  A_con <- rbind(fwd_good_full, fwd_bad_full, simplex_full)
  lhs   <- c(lhs_good, lhs_bad, lhs_simp)
  rhs   <- c(rhs_good, rhs_bad, rhs_simp)
  
  f_bound <- as.vector(outer(n_j_V[bad_rows], rep(1, P)))
  lower   <- rep(0, n_vars_full)
  upper   <- c(rep(1, KP), f_bound, f_bound)
  
  cat("Solving pre-processing LP...\n")
  res <- highs_solve(
    L     = obj,
    A     = A_con,
    lhs   = lhs,
    rhs   = rhs,
    lower = lower,
    upper = upper
  )
  
  cat("Status:    ", res$info$primal_solution_status, "\n")
  cat("Total |F|: ", 
      round(res$info$objective_function_value, 4), "\n\n")
  
  if (res$info$primal_solution_status != "Feasible") {
    cat("LP infeasible: good rows cannot be exactly satisfied.\n")
    cat("Consider expanding the set of bad rows.\n")
    return(NULL)
  }
  
  Theta <- matrix(res$primal_solution[1:KP], nrow=K, ncol=P)
  f_pos <- matrix(res$primal_solution[(KP+1):(KP+n_f)],
                   nrow=n_bad, ncol=P)
  f_neg <- matrix(res$primal_solution[(KP+n_f+1):(KP+2*n_f)],
                   nrow=n_bad, ncol=P)
  F_bad <- f_pos - f_neg
  
  cat("F adjustment by bad polling place and party:\n")
  F_df <- as.data.frame(round(F_bad, 2))
  colnames(F_df) <- paste0("Party", 1:P)
  rownames(F_df) <- rownames(A_raw)[bad_rows]
  print(F_df)
  
  # --- QP: find E for bad rows ---
  # min ||e_j||^2
  # s.t. Theta' e_j = F_bad[j,]    (achieve exact vote effect)
  #      1' e_j = delta_j[bad]     (bridge row sum discrepancy)  <-- CHANGED
  #      e_j >= -A_raw[bad_rows[j],] (non-negativity of A*)
  
  cat("\nFinding minimum norm row adjustments E...\n")
  E_bad <- matrix(0, n_bad, K)
  
  for (idx in seq_along(bad_rows)) {
    j   <- bad_rows[idx]
    f_j <- F_bad[idx, ]
    d_j <- delta_j[j]   # required change in row sum
    
    if (sum(abs(f_j)) < tol && abs(d_j) < tol) {
      cat("  Row", j, ": no adjustment needed\n")
      next
    }
    
    # Equality constraints:
    # [Theta'  ] e_j = f_j    (P rows: vote effect)
    # [1_K'    ] e_j = d_j    (1 row:  row sum correction)
    C_eq <- rbind(
      Matrix::Matrix(t(Theta), sparse=TRUE),      # P x K
      Matrix::Matrix(t(rep(1,K)), sparse=TRUE)    # 1 x K
    )
    l_eq <- c(f_j, d_j)
    u_eq <- c(f_j, d_j)
    
    # Lower bound: e_j >= -A_raw[j,]
    C_lb <- Matrix::Diagonal(K)
    l_lb <- -A_raw[j,]
    u_lb <- rep(Inf, K)
    
    C <- rbind(C_eq, C_lb)
    l <- c(l_eq, l_lb)
    u <- c(u_eq, u_lb)
    
    prob <- osqp::osqp(
      P    = 2 * Matrix::Diagonal(K),
      q    = rep(0, K),
      A    = C,
      l    = l,
      u    = u,
      pars = osqp::osqpSettings(
        verbose  = FALSE,
        eps_abs  = 1e-9,
        eps_rel  = 1e-9,
        max_iter = 50000,
        polish   = TRUE
      )
    )
    
    result <- prob@Solve()
    
    if (result$info$status %in% c("solved", "solved_inaccurate")) {
      E_bad[idx,] <- result$x
      cat("  Row", j, 
          "(", rownames(A_raw)[j], ")",
          ": ||e||=", round(sqrt(sum(result$x^2)), 4),
          " row sum change:", round(sum(result$x), 4),
          " target:", round(d_j, 4), "\n")
    } else {
      cat("  Row", j, 
          "(", rownames(A_raw)[j], ")",
          ": QP", result$info$status, "\n")
    }
  }
  
  # Construct A*
  A_star <- A_raw
  A_star[bad_rows,] <- A_raw[bad_rows,] + E_bad
  
  # Verification
  cat("\nVerification of A*:\n")
  cat("  Any negative entries:         ", any(A_star < -tol), "\n")
  cat("  Row sum deviations from n_j_V:\n")
  row_sum_errs <- rowSums(A_star) - n_j_V
  print(round(row_sum_errs, 6))
  cat("  Max |row sum error|:          ",
      round(max(abs(row_sum_errs)), 8), "\n")
  cat("  Frobenius norm of E:          ",
      round(norm(E_bad, "F"), 6), "\n")
  
  # Does A* Theta = V exactly?
  resid <- V_counts - A_star %*% Theta
  cat("  Max |A* Theta - V|:           ",
      round(max(abs(resid)), 8), "\n")
  
  # Feasibility checks
  cat("\nFeasibility of A* (party by party):\n")
  for (p in 1:P) {
    chk <- highs_solve(
      L     = rep(0, K),
      A     = A_star,
      lhs   = V_counts[,p],
      rhs   = V_counts[,p],
      lower = rep(0, K),
      upper = rep(1, K)
    )
    cat("  Party", p, ":", chk$info$primal_solution_status, "\n")
  }
  
  # Joint feasibility
  fwd_star <- Matrix::kronecker(
    Matrix::Diagonal(P),
    Matrix::Matrix(A_star, sparse=TRUE))
  simp2 <- Matrix::kronecker(
    Matrix::Matrix(t(rep(1,P)), sparse=TRUE),
    Matrix::Diagonal(K))
  
  chk_joint <- highs_solve(
    L     = rep(0, KP),
    A     = rbind(fwd_star, simp2),
    lhs   = c(as.vector(V_counts), rep(1,K)),
    rhs   = c(as.vector(V_counts), rep(1,K)),
    lower = rep(0, KP),
    upper = rep(1, KP)
  )
  cat("\n  Joint feasibility of A*:",
      chk_joint$info$primal_solution_status, "\n")
  
  list(
    A_star    = A_star,
    A_raw     = A_raw,
    E_bad     = E_bad,
    F_bad     = F_bad,
    Theta     = Theta,
    delta_j   = delta_j,
    good_rows = good_rows,
    bad_rows  = bad_rows,
    resid     = resid
  )
}

res <- preprocess_allocation_v3(A_raw, V_counts, bad_rows)
save(res,V_counts,file = here("data/t_wentworth_mat_adjusted.RData"))

## can we integer round A* without breaking feasibility?
load(here("data/t_wentworth_mat_adjusted.RData"))
round_row_constrained <- function(x_row, target_sum) {
  rounded  <- round(x_row)
  surplus  <- sum(rounded) - target_sum
  
  if (surplus == 0) return(rounded)
  
  # Only adjust "big" entries — don't push zeros negative
  nonzero <- which(rounded > 1)
  
  if (surplus > 0) {
    # Remove 1s from largest entries first (relative impact smallest)
    idx <- nonzero[order(rounded[nonzero], decreasing = TRUE)[seq_len(surplus)]]
    rounded[idx] <- rounded[idx] - 1
  } else {
    # Add 1s to largest entries first
    idx <- order(rounded, decreasing = TRUE)[seq_len(-surplus)]
    rounded[idx] <- rounded[idx] + 1
  }
  rounded
}

A_star_int <- t(mapply(
  round_row_constrained,
  asplit(res$A_star, 1),       # list of rows
  as.list(n_j_V)          # target row sums
))

A_star_int_2 <- apply(res$A_star, 1, round) |> t()

# Verify
all(rowSums(A_star_int) == n_j_V)


# Joint feasibility WITH simplex constraint
find_feasible_withsimplex <- function(A_raw, V_counts, tol = 1e-6) {
  require(highs)
  J <- nrow(A_raw); K <- ncol(A_raw); P <- ncol(V_counts)
  KP <- K * P
  
  fwd <- Matrix::kronecker(
    Matrix::Diagonal(P),
    Matrix::Matrix(A_raw, sparse = TRUE))
  
  simplex <- Matrix::kronecker(
    Matrix::Matrix(t(rep(1, P)), sparse = TRUE),
    Matrix::Diagonal(K))
  
  A_con <- rbind(fwd, simplex)
  lhs   <- c(as.vector(V_counts), rep(1, K))
  rhs   <- lhs
  
  res <- highs_solve(
    L     = rep(0, KP),
    A     = A_con,
    lhs   = lhs,
    rhs   = rhs,
    lower = rep(0, KP),
    upper = rep(1, KP),
    control = highs_control(log_to_console = TRUE)
  )
  
  cat("Joint feasibility WITH simplex:   ", 
      res$info$primal_solution_status, "\n")
  res
}

A_fix <- res$A_star
A_fix[A_fix < .Machine$double.eps] <- 0
z <- find_feasible_withsimplex(A_fix,V_counts)
z <- find_feasible_withsimplex(A_star_int,V_counts)
