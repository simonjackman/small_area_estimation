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

library(highs)
library(Matrix)
library(CVXR)

# -------------------------------------------------------
# Stage 1: LP over vote-count effects (unchanged)
# -------------------------------------------------------
phase1_highs <- function(A_raw, v_p) {
  J <- nrow(A_raw); K <- ncol(A_raw)
  n_vars <- K + 2*J
  res <- highs_solve(
    L     = c(rep(0, K), rep(1, J), rep(1, J)),
    A     = cbind(A_raw, diag(J), -diag(J)),
    lhs   = v_p, rhs = v_p,
    lower = rep(0, n_vars),
    upper = c(rep(1, K), rep(Inf, 2*J))
  )
  list(
    status       = res$info$primal_solution_status,
    theta        = res$primal_solution[1:K],
    s_pos        = res$primal_solution[(K+1):(K+J)],
    s_neg        = res$primal_solution[(K+J+1):(K+2*J)],
    signed_slack = res$primal_solution[(K+1):(K+J)] -
                   res$primal_solution[(K+J+1):(K+2*J)],
    total_slack  = sum(res$primal_solution[(K+1):(K+2*J)])
  )
}

# -------------------------------------------------------
# Stage 2: KL divergence row adjustment
# -------------------------------------------------------
stage2_kl <- function(Theta_star, f_star_j, a_j, n_j_V,
                       tol = 1e-8) {
  # Theta_star: K x P matrix from Stage 1
  # f_star_j:  P-vector, net vote-count effect at this row
  # a_j:       K-vector, original allocation row (counts)
  # n_j_V:     scalar, authoritative polling place turnout
  
  K <- length(a_j)
  P <- ncol(Theta_star)
  
  # Active SA1s only: zero entries stay zero
  # KL divergence is infinite if a_star_k > 0 and a_k = 0
  active <- which(a_j > tol)
  n_act  <- length(active)
  
  if (n_act == 0) {
    cat("  No active SA1s for this row\n")
    return(list(status = "skipped", a_star = a_j, e_j = rep(0, K)))
  }
  
  a_act       <- a_j[active]
  Theta_act   <- Theta_star[active, , drop = FALSE]  # n_act x P
  
  # CVXR variable: adjusted counts for active SA1s
  a_star_act <- Variable(n_act, nonneg = TRUE)
  
  # KL divergence objective: sum_k kl_div(a_star_k, a_k)
  # CVXR kl_div(x,y) = x*log(x/y) - x + y
  obj <- sum(kl_div(a_star_act, a_act))
  
  # Constraints:
  # (1) Vote-count effect: Theta_act' a_star_act = Theta_act' a_act + f_star_j
  #     i.e. the adjusted active entries must produce the required F
  v_target <- as.vector(t(Theta_act) %*% a_act) + f_star_j  # P-vector
  
  # (2) Row sum: sum(a_star_act) + sum(a_j[-active]) = n_j_V
  #     Since inactive SA1s stay at zero: sum(a_star_act) = n_j_V
  fixed_sum <- sum(a_j[-active])   # contribution of fixed-zero SA1s
  
  constraints <- list(
    t(Theta_act) %*% a_star_act == v_target,
    sum(a_star_act) == n_j_V - fixed_sum
  )
  
    prob <- Problem(Minimize(obj), constraints)
  
  result <- tryCatch(
    solve(prob, solver = "ECOS", FEASTOL = 1e-6, RELTOL = 1e-6, ABSTOL = 1e-6),
    error = function(e) {
      message("  ECOS failed, trying SCS...")
      solve(prob, solver = "SCS", eps = 1e-6)
    }
  )
  
  if (result$status %in% c("optimal", "optimal_inaccurate")) {
    a_star_full         <- a_j
    a_star_full[active] <- as.vector(result$getValue(a_star_act))
    a_star_full         <- pmax(a_star_full, 0)  # numerical safety
    
    return(list(
      status  = result$status,
      a_star  = a_star_full,
      e_j     = a_star_full - a_j,
      obj_val = result$value
    ))
  } else {
    cat("  KL solve status:", result$status, "\n")
    cat("  Falling back to QP (squared Euclidean)\n")
    return(list(status = result$status, a_star = NULL, e_j = NULL))
  }
}

# -------------------------------------------------------
# Main pre-processing function
# -------------------------------------------------------
preprocess_allocation_kl <- function(A_raw, V_counts,
                                      bad_rows,
                                      tol = 1e-6) {
  J  <- nrow(A_raw); K <- ncol(A_raw); P <- ncol(V_counts)
  KP <- K * P
  good_rows <- setdiff(1:J, bad_rows)
  n_bad     <- length(bad_rows)
  
  n_j_V <- rowSums(V_counts)   # authoritative PP totals
  n_j_A <- rowSums(A_raw)      # original A row sums
  delta_j <- n_j_V - n_j_A
  
  cat("Row sum discrepancies at bad rows:\n")
  print(data.frame(
    polling_place = rownames(A_raw)[bad_rows],
    n_j_A         = n_j_A[bad_rows],
    n_j_V         = n_j_V[bad_rows],
    delta         = delta_j[bad_rows]
  ))
  cat("\n")
  
  # ---- Stage 1: LP ----------------------------------------
  cat("Stage 1: Running Phase 1 LPs...\n")
  signed_slack <- matrix(0, J, P)
  theta_phase1 <- matrix(0, K, P)
  
  for (p in 1:P) {
    cat("  Party", p, "... ")
    res <- phase1_highs(A_raw, V_counts[, p])
    cat("status:", res$status,
        "total slack:", round(res$total_slack, 4), "\n")
    theta_phase1[, p] <- res$theta
    signed_slack[, p] <- res$signed_slack
  }
  
  # LP over F_bad
  cat("\nStage 1: Solving joint LP for F_bad...\n")
  n_f         <- n_bad * P
  n_vars_full <- KP + 2 * n_f
  
  A_good <- A_raw[good_rows, , drop=FALSE]
  V_good <- V_counts[good_rows, , drop=FALSE]
  A_bad  <- A_raw[bad_rows,  , drop=FALSE]
  V_bad  <- V_counts[bad_rows,  , drop=FALSE]
  
  fwd_good <- Matrix::kronecker(Matrix::Diagonal(P),
               Matrix::Matrix(A_good, sparse=TRUE))
  fwd_bad  <- Matrix::kronecker(Matrix::Diagonal(P),
               Matrix::Matrix(A_bad,  sparse=TRUE))
  simplex  <- Matrix::kronecker(
               Matrix::Matrix(t(rep(1,P)), sparse=TRUE),
               Matrix::Diagonal(K))
  I_f      <- Matrix::Diagonal(n_f)
  
  fwd_good_full <- cbind(fwd_good,
    Matrix::Matrix(0, nrow(fwd_good), 2*n_f, sparse=TRUE))
  fwd_bad_full  <- cbind(fwd_bad, I_f, -I_f)
  simplex_full  <- cbind(simplex,
    Matrix::Matrix(0, K, 2*n_f, sparse=TRUE))
  
  A_con <- rbind(fwd_good_full, fwd_bad_full, simplex_full)
  lhs   <- c(as.vector(V_good), as.vector(V_bad), rep(1, K))
  rhs   <- lhs
  f_bound <- as.vector(outer(n_j_V[bad_rows], rep(1, P)))
  
  res_lp <- highs_solve(
    L     = c(rep(0, KP), rep(1, n_f), rep(1, n_f)),
    A     = A_con, lhs = lhs, rhs = rhs,
    lower = rep(0, n_vars_full),
    upper = c(rep(1, KP), f_bound, f_bound)
  )
  
  cat("LP status:    ", res_lp$info$primal_solution_status, "\n")
  cat("Total |F|:    ",
      round(res_lp$info$objective_function_value, 4), "\n\n")
  
  if (res_lp$info$primal_solution_status != "Feasible") {
    cat("LP infeasible: expand bad_rows to include more rows.\n")
    return(NULL)
  }
  
  Theta_star <- matrix(res_lp$primal_solution[1:KP], K, P)
  f_pos      <- matrix(res_lp$primal_solution[(KP+1):(KP+n_f)],
                        n_bad, P)
  f_neg      <- matrix(res_lp$primal_solution[(KP+n_f+1):(KP+2*n_f)],
                        n_bad, P)
  F_bad      <- f_pos - f_neg
  
  cat("F adjustment by bad PP and party:\n")
  F_df <- as.data.frame(round(F_bad, 2))
  colnames(F_df) <- paste0("Party", 1:P)
  rownames(F_df) <- rownames(A_raw)[bad_rows]
  print(F_df)
  
  # ---- Stage 2: KL divergence row adjustment --------------
  cat("\nStage 2: KL divergence row adjustments...\n")
  E_bad  <- matrix(0, n_bad, K)
  A_star <- A_raw
  
  for (idx in seq_along(bad_rows)) {
    j   <- bad_rows[idx]
    f_j <- F_bad[idx, ]
    
    if (sum(abs(f_j)) < tol && abs(delta_j[j]) < tol) {
      cat("  Row", j, "(", rownames(A_raw)[j], "): no adjustment needed\n")
      next
    }
    
    cat("  Row", j, "(", rownames(A_raw)[j], "):",
        "||f||=", round(sqrt(sum(f_j^2)), 4),
        "delta=", round(delta_j[j], 2), "... ")
    
    res2 <- stage2_kl(
      Theta_star = Theta_star,
      f_star_j   = f_j,
      a_j        = A_raw[j, ],
      n_j_V      = n_j_V[j],
      tol        = tol
    )
    
    if (!is.null(res2$e_j)) {
      E_bad[idx, ]    <- res2$e_j
      A_star[j, ]     <- res2$a_star
      kl_val          <- res2$obj_val
      cat("status:", res2$status,
          "KL:", round(kl_val, 6),
          "||e||_1:", round(sum(abs(res2$e_j)), 4), "\n")
    } else {
      cat("FAILED - row unchanged\n")
    }
  }
  
  # ---- Verification ---------------------------------------
  cat("\nVerification of A*:\n")
  cat("  Any negative entries:          ", any(A_star < -tol), "\n")
  cat("  Min entry:                     ",
      round(min(A_star), 8), "\n")
  cat("  Max |row sum - n_j_V| bad rows:",
      round(max(abs(rowSums(A_star)[bad_rows] - n_j_V[bad_rows])), 8),"\n")
  cat("  Max |row sum - n_j_V| good rows:",
      round(max(abs(rowSums(A_star)[good_rows] - n_j_V[good_rows])), 8),"\n")
  cat("  Frobenius norm of E:           ",
      round(norm(E_bad, "F"), 6), "\n")
  
  # KL divergence of A* from A (total adjustment magnitude)
  kl_total <- sum(ifelse(A_star > tol & A_raw > tol,
                          A_star * log(A_star/A_raw) - A_star + A_raw,
                          0), na.rm = TRUE)
  cat("  Total KL(A* || A):             ",
      round(kl_total, 6), "\n")
  
  # Feasibility checks
  cat("\nFeasibility of A* (party by party):\n")
  for (p in 1:P) {
    chk <- highs_solve(
      L = rep(0, K), A = A_star,
      lhs = V_counts[,p], rhs = V_counts[,p],
      lower = rep(0, K), upper = rep(1, K)
    )
    cat("  Party", p, ":", chk$info$primal_solution_status, "\n")
  }
  
  # Joint feasibility
  fwd_star <- Matrix::kronecker(Matrix::Diagonal(P),
               Matrix::Matrix(A_star, sparse=TRUE))
  simp2    <- Matrix::kronecker(
               Matrix::Matrix(t(rep(1,P)), sparse=TRUE),
               Matrix::Diagonal(K))
  chk_joint <- highs_solve(
    L     = rep(0, KP),
    A     = rbind(fwd_star, simp2),
    lhs   = c(as.vector(V_counts), rep(1, K)),
    rhs   = c(as.vector(V_counts), rep(1, K)),
    lower = rep(0, KP), upper = rep(1, KP)
  )
  cat("\n  Joint feasibility of A*:",
      chk_joint$info$primal_solution_status, "\n")
  
  list(
    A_star     = A_star,
    A_raw      = A_raw,
    E_bad      = E_bad,
    F_bad      = F_bad,
    Theta_star = Theta_star,
    delta_j    = delta_j,
    good_rows  = good_rows,
    bad_rows   = bad_rows,
    kl_total   = kl_total
  )
}

res <- preprocess_allocation_kl(A_raw, V_counts, bad_rows)
save(res,V_counts,file = here("data/t_wentworth_mat_adjusted.RData"))

diagnose_kl_infeasibility <- function(result, A_raw, V_counts,
                                       bad_rows, tol = 1e-6) {
  J <- nrow(A_raw); K <- ncol(A_raw); P <- ncol(V_counts)
  n_j_V <- rowSums(V_counts)
  A_star <- result$A_star
  
  cat("=== KL Solution Diagnostics ===\n\n")
  
  # 1. Forward equation residuals at bad rows, by party
  cat("Forward equation residuals |A* theta - v_p| at bad rows:\n")
  for (p in 1:P) {
    # Find a theta_p satisfying A_star theta_p = V_counts[,p]
    # using the KL Theta_star as starting point
    resid <- V_counts[bad_rows, p] - 
              as.vector(A_star[bad_rows, ] %*% result$Theta_star[, p])
    cat(sprintf("  Party %d: max |resid| = %.6f  sum |resid| = %.6f\n",
                p, max(abs(resid)), sum(abs(resid))))
  }
  
  # 2. Row sum check
  cat("\nRow sum check (A* rows vs n_j_V):\n")
  for (j in bad_rows) {
    cat(sprintf("  PP %d (%s): rowSum=%.4f  n_j_V=%.4f  diff=%.6f\n",
                j, rownames(A_raw)[j],
                sum(A_star[j,]), n_j_V[j],
                sum(A_star[j,]) - n_j_V[j]))
  }
  
  # 3. Non-negativity
  cat("\nNon-negativity check:\n")
  neg_entries <- which(A_star < -tol, arr.ind = TRUE)
  if (nrow(neg_entries) > 0) {
    cat("  Negative entries found:\n")
    for (i in 1:nrow(neg_entries)) {
      cat(sprintf("    A*[%d,%d] = %.8f\n",
                  neg_entries[i,1], neg_entries[i,2],
                  A_star[neg_entries[i,1], neg_entries[i,2]]))
    }
  } else {
    cat("  All entries non-negative\n")
  }
  
  # 4. Zero-entry constraint check
  # Which SA1s have zero in A_raw but are needed by F_bad?
  cat("\nZero-entry constraint check:\n")
  for (idx in seq_along(bad_rows)) {
    j   <- bad_rows[idx]
    f_j <- result$F_bad[idx, ]
    zero_sa1s <- which(A_raw[j, ] <= tol)
    if (length(zero_sa1s) > 0) {
      # Can Theta_star restricted to zero SA1s contribute to f_j?
      theta_zero <- result$Theta_star[zero_sa1s, , drop=FALSE]
      required   <- f_j - as.vector(
        t(result$Theta_star[-zero_sa1s, , drop=FALSE]) %*%
        A_star[j, -zero_sa1s])
      cat(sprintf("  PP %d: %d zero SA1s, required contribution from zeros: %s\n",
                  j, length(zero_sa1s), 
                  paste(round(required, 4), collapse=", ")))
    }
  }
  
  # 5. Feasibility slack by party on A_star
  cat("\nPhase 1 slack on A_star by party:\n")
  for (p in 1:P) {
    res <- phase1_highs(A_star, V_counts[, p])
    cat(sprintf("  Party %d: status=%s  slack=%.6f\n",
                p, res$status, res$total_slack))
  }
}

diagnose_kl_infeasibility(res, A_raw, V_counts, bad_rows)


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
