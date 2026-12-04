# alternating problem 
library(tidyverse)
library(here)
library(lpSolve)

load(here("data/t_wentworth_mat.RData"))

A_raw <- sa1_wentworth |> 
  select(SA1,pp_nm,votes_adjusted) |> 
  pivot_wider(names_from = SA1, values_from = votes_adjusted, values_fill = 0) |>
  select(-pp_nm) |> 
  as.matrix()

V_counts <- y |>
  select(IND,GRN,ON,LP,ALP,Teal,INF) |> 
  as.matrix()

Y   <- sweep(V_counts, 1, rowSums(V_counts), "/")  # shares, J x P

## adjust rows of A_raw so rowsums match rowsums of V_counts (should be close already)
A_raw <- sweep(A_raw, 1, rowSums(V_counts) / rowSums(A_raw), "*")
round_row_constrained <- function(x_row, target_sum) {
  floors    <- floor(x_row)
  remainder <- x_row - floors
  deficit   <- target_sum - sum(floors)
  # Allocate deficit to entries with largest remainders
  idx <- order(remainder, decreasing = TRUE)[seq_len(deficit)]
  floors[idx] <- floors[idx] + 1
  floors
}

n_j_V <- rowSums(V_counts)

A_raw_int <- t(mapply(
  round_row_constrained,
  asplit(A_raw, 1),       # list of rows
  as.list(n_j_V)          # target row sums
))

# Verify
all(rowSums(A_raw_int) == n_j_V)

## party-by-party feasibility check --------------------------------
A_int <- sweep(A_raw_int, 1, n_j_V, "/")

## highs ------------------------------------------------------------
library(highs)

phase1_highs <- function(A_raw, v_p, tol = 1e-6) {
  J <- nrow(A_raw); K <- ncol(A_raw)
  n_vars <- K + 2*J
  
  obj     <- c(rep(0, K), rep(1, J), rep(1, J))
  con_mat <- cbind(A_raw, diag(J), -diag(J))
  con_mat[abs(con_mat) < 1e-12] <- 0
  lower   <- rep(0, n_vars)
  upper   <- c(rep(1, K), rep(Inf, 2*J))
  
  res <- highs_solve(        # <-- was highs_solver()
    L     = obj,
    A     = con_mat,
    lhs   = v_p,
    rhs   = v_p,
    lower = lower,
    upper = upper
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

# Run for all parties with timeout protection
P <- ncol(V_counts)
for (p in 1:P) {
  cat("Party", p, "... ")
  result <- tryCatch(
    withCallingHandlers(
      phase1_highs(A_raw, V_counts[, p]),
      warning = function(w) invokeRestart("muffleWarning")
    ),
    error = function(e) {
      cat("ERROR:", e$message, "\n")
      return(NULL)
    }
  )
  if (!is.null(result)) {
    cat("status:", result$status,
        "total slack:", round(result$total_slack, 4), "\n")
  }
}

# Largest remainder rounding preserving row sums
round_preserve_rowsums <- function(A, target_rowsums) {
  J <- nrow(A); K <- ncol(A)
  A_int <- matrix(0L, J, K)
  
  for (j in 1:J) {
    n_j   <- round(target_rowsums[j])
    row   <- A[j,] / sum(A[j,]) * n_j
    floors  <- floor(row)
    resid   <- row - floors
    deficit <- n_j - sum(floors)
    
    if (deficit > 0) {
      top_k <- order(resid, decreasing = TRUE)[seq_len(deficit)]
      floors[top_k] <- floors[top_k] + 1
    }
    A_int[j,] <- as.integer(floors)
  }
  A_int
}

# Iterate adjustment if rounding destroys feasibility
iterate_adjustment <- function(A_int, V_counts, tol = 1e-6, 
                                max_iter = 25) {
  J <- nrow(A_int); K <- ncol(A_int); P <- ncol(V_counts)
  n_j <- rowSums(A_int)
  
  for (iter in 1:max_iter) {
    cat("  Iteration", iter, "\n")
    
    signed_slack <- matrix(0, J, P)
    theta_p1     <- matrix(0, K, P)
    all_feasible <- TRUE
    
    for (p in 1:P) {
      res <- phase1_highs(A_int, V_counts[, p])
      if (res$total_slack > tol) {
        all_feasible <- FALSE
        signed_slack[, p] <- res$signed_slack
        theta_p1[, p]     <- res$theta
      }
    }
    
    if (all_feasible) {
      cat("  Feasibility achieved at iteration", iter, "\n")
      return(A_int)
    }
    
    # Apply correction to integer matrix
    TtT     <- t(theta_p1) %*% theta_p1
    TtT_inv <- tryCatch(solve(TtT), error = function(e) MASS::ginv(TtT))
    
    E <- matrix(0, J, K)
    for (j in 1:J) {
      if (sum(abs(signed_slack[j,])) < tol) next
      E[j,] <- theta_p1 %*% TtT_inv %*% signed_slack[j,]
    }
    
    A_int <- round_preserve_rowsums(pmax(A_int + E, 0), n_j)
  }
  
  cat("  Max iterations reached without achieving feasibility\n")
  A_int
}

adjust_allocation <- function(A_raw, V_counts, tol = 1e-6) {
  
  J <- nrow(A_raw); K <- ncol(A_raw); P <- ncol(V_counts)
  n_j <- rowSums(A_raw)
  
  # Step 1: Phase 1 LP for each party via HiGHS
  cat("Running Phase 1 LPs...\n")
  signed_slack  <- matrix(0, J, P)
  theta_phase1  <- matrix(0, K, P)
  
  for (p in 1:P) {
    cat("  Party", p, "... ")
    res <- phase1_highs(A_raw, V_counts[, p])
    cat("status:", res$status, 
        "total slack:", round(res$total_slack, 4), "\n")
    theta_phase1[, p]  <- res$theta
    signed_slack[, p]  <- res$signed_slack
  }
  
  cat("\nSlack summary by party:\n")
  print(round(colSums(abs(signed_slack)), 4))
  
  cat("\nSlack summary by polling place:\n")
  slack_by_pp <- rowSums(abs(signed_slack))
  print(round(slack_by_pp, 4))
  
  # Step 2: minimum Frobenius norm adjustment to A
  # For each row j of E independently, solve:
  # min ||e_j||^2 s.t. theta_phase1' e_j = signed_slack[j,]
  # Solution: e_j = theta_phase1 (theta_phase1' theta_phase1)^{-1} signed_slack[j,]
  
  TtT     <- t(theta_phase1) %*% theta_phase1   # P x P
  TtT_inv <- tryCatch(
    solve(TtT),
    error = function(e) {
      cat("TtT singular, using pseudoinverse\n")
      MASS::ginv(TtT)
    }
  )
  
  E <- matrix(0, J, K)
  for (j in 1:J) {
    E[j,] <- theta_phase1 %*% TtT_inv %*% signed_slack[j,]
  }
  
  A_adj <- A_raw + E
  
  cat("\nContinuous adjustment diagnostics:\n")
  cat("  Frobenius norm of E:        ", round(norm(E, "F"), 6), "\n")
  cat("  Max absolute entry of E:    ", round(max(abs(E)), 6), "\n")
  cat("  Any negative entries in A:  ", any(A_adj < -tol), "\n")
  cat("  Min entry in A_adj:         ", round(min(A_adj), 6), "\n")
  cat("  Max row sum deviation:      ", 
      round(max(abs(rowSums(A_adj) - n_j)), 6), "\n")
  
  # Step 3: check feasibility of continuous adjustment
  cat("\nFeasibility check (continuous adjustment):\n")
  feasible_continuous <- logical(P)
  for (p in 1:P) {
    res <- phase1_highs(A_adj, V_counts[, p])
    feasible_continuous[p] <- res$total_slack < tol
    cat("  Party", p, ":", 
        ifelse(feasible_continuous[p], "FEASIBLE", "INFEASIBLE"),
        "(slack:", round(res$total_slack, 6), ")\n")
  }
  
  # Step 4: if continuous adjustment feasible, round to integers
  if (all(feasible_continuous)) {
    cat("\nContinuous adjustment feasible - rounding to integers...\n")
    A_adj_int <- round_preserve_rowsums(pmax(A_adj, 0), n_j)
    
    # Step 5: check feasibility after rounding
    cat("\nFeasibility check (integer adjustment):\n")
    feasible_integer <- logical(P)
    for (p in 1:P) {
      res <- phase1_highs(A_adj_int, V_counts[, p])
      feasible_integer[p] <- res$total_slack < tol
      cat("  Party", p, ":", 
          ifelse(feasible_integer[p], "FEASIBLE", "INFEASIBLE"),
          "(slack:", round(res$total_slack, 6), ")\n")
    }
    
    if (!all(feasible_integer)) {
      cat("\nRounding destroyed feasibility.",
          "Iterating adjustment on integer matrix...\n")
      # One more pass of Phase 1 on the rounded matrix
      A_adj_int <- iterate_adjustment(A_adj_int, V_counts, tol)
    }
    
  } else {
    cat("\nContinuous adjustment insufficient.",
        "Infeasibility is structural.\n")
    cat("Recommend relaxed QP with forward model as soft constraint.\n")
    A_adj_int <- NULL
  }
  
  list(
    A_raw            = A_raw,
    A_adj            = A_adj_int,
    A_adj_continuous = A_adj,
    E                = E,
    signed_slack     = signed_slack,
    theta_phase1     = theta_phase1,
    norm_E           = norm(E, "F"),
    feasible_continuous = feasible_continuous,
    feasible_integer    = if (all(feasible_continuous)) 
                            feasible_integer else rep(FALSE, P)
  )
}

A_adj_result <- adjust_allocation(A_raw, V_counts)

## quadratic programming approach, no negative A entries
library(osqp)

adjust_allocation_nonneg <- function(A_raw, V_counts, tol = 1e-6) {
  
  J <- nrow(A_raw); K <- ncol(A_raw); P <- ncol(V_counts)
  n_j <- rowSums(A_raw)
  
  # Step 1: Phase 1 LPs
  cat("Running Phase 1 LPs...\n")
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
  
  # Step 2: per-row QP with:
  #   (a) slack constraints:       Theta_phase1' e_j = s_j
  #   (b) row-sum preservation:    1' e_j = 0
  #   (c) non-negativity of A+E:   e_j >= -A_raw[j,]
  
  cat("\nSolving per-row QPs (preserving row sums, non-negative)...\n")
  E <- matrix(0, J, K)
  row_qp_status <- character(J)
  
  for (j in 1:J) {
    s_j <- signed_slack[j, ]
    a_j <- A_raw[j, ]
    
    if (sum(abs(s_j)) < tol) {
      row_qp_status[j] <- "skipped"
      next
    }
    
    # Equality constraints stacked:
    # [Theta_phase1'  ] e_j = s_j      (P rows)
    # [1_K'           ] e_j = 0        (1 row)
    C_eq <- rbind(
      Matrix::Matrix(t(theta_phase1), sparse = TRUE),  # P x K
      Matrix::Matrix(t(rep(1, K)),    sparse = TRUE)   # 1 x K
    )
    
    lhs_eq <- c(s_j, 0)
    rhs_eq <- c(s_j, 0)
    
    # Bound constraints: e_j >= -a_j (no upper bound)
    C_lb <- Matrix::Diagonal(K)
    lhs_lb <- -a_j
    rhs_lb <- rep(Inf, K)
    
    # Combined
    C <- rbind(C_eq, C_lb)
    l <- c(lhs_eq, lhs_lb)
    u <- c(rhs_eq, rhs_lb)
    
    Pmat <- 2 * Matrix::Diagonal(K)
    qvec <- rep(0, K)
    
    prob <- osqp::osqp(
      P    = Pmat,
      q    = qvec,
      A    = C,
      l    = l,
      u    = u,
      pars = osqp::osqpSettings(
        verbose  = FALSE,
        eps_abs  = 1e-9,
        eps_rel  = 1e-9,
        max_iter = 20000,
        polishing   = TRUE
      )
    )
    
    result <- prob@Solve()
    row_qp_status[j] <- result$info$status
    
    if (result$info$status %in% c("solved", "solved_inaccurate")) {
      E[j, ] <- result$x
    } else {
      cat("  Row", j, "(", rownames(A_raw)[j], ")",
          "QP infeasible - slack cannot be absorbed",
          "within non-negative row-sum-preserving adjustment\n")
    }
  }
  
  A_adj <- A_raw + E
  
  # Diagnostics
  cat("\nAdjustment diagnostics:\n")
  cat("  Frobenius norm of E:           ", round(norm(E, "F"), 6), "\n")
  cat("  Max absolute entry of E:       ", round(max(abs(E)), 6), "\n")
  cat("  Any negative entries in A_adj: ", any(A_adj < -tol), "\n")
  cat("  Min entry in A_adj:            ", round(min(A_adj), 8), "\n")
  cat("  Max row sum deviation:         ",
      round(max(abs(rowSums(A_adj) - n_j)), 8), "\n")
  cat("  Max col sum change:            ",
      round(max(abs(colSums(A_adj) - colSums(A_raw))), 4), "\n")
  
  # Row QP status summary
  cat("\nPer-row QP status:\n")
  print(table(row_qp_status))
  
  # Flag rows where adjustment failed
  failed_rows <- which(!row_qp_status %in% c("solved", "solved_inaccurate",
                                               "skipped"))
  if (length(failed_rows) > 0) {
    cat("\nRows where slack could not be absorbed:\n")
    for (j in failed_rows) {
      cat("  PP", j)
      if (!is.null(rownames(A_raw))) cat(" (", rownames(A_raw)[j], ")")
      cat(" - slack:", round(signed_slack[j,], 4), "\n")
    }
  }
  
  # Step 3: feasibility check
  cat("\nFeasibility check (continuous, row-sum-preserving, non-negative):\n")
  feasible_continuous <- logical(P)
  for (p in 1:P) {
    res <- phase1_highs(A_adj, V_counts[, p])
    feasible_continuous[p] <- res$total_slack < tol
    cat("  Party", p, ":",
        ifelse(feasible_continuous[p], "FEASIBLE", "INFEASIBLE"),
        "(slack:", round(res$total_slack, 6), ")\n")
  }
  
  # Step 4: round to integers preserving row sums
  A_adj_int <- NULL
  feasible_integer <- rep(FALSE, P)
  
  if (all(feasible_continuous)) {
    cat("\nRounding to integers (preserving row sums)...\n")
    A_adj_int <- round_preserve_rowsums(A_adj, n_j)
    
    cat("\nFeasibility check (integer):\n")
    for (p in 1:P) {
      res <- phase1_highs(A_adj_int, V_counts[, p])
      feasible_integer[p] <- res$total_slack < tol
      cat("  Party", p, ":",
          ifelse(feasible_integer[p], "FEASIBLE", "INFEASIBLE"),
          "(slack:", round(res$total_slack, 6), ")\n")
    }
    
    if (!all(feasible_integer)) {
      cat("\nRounding destroyed feasibility - iterating...\n")
      A_adj_int <- iterate_adjustment(A_adj_int, V_counts, tol)
    }
    
  } else {
    cat("\nInfeasibility cannot be resolved within constraints:\n")
    cat("  - preserving polling place totals\n")
    cat("  - non-negative entries\n")
    cat("Recommend relaxed QP treating forward equation as soft constraint.\n")
  }
  
  list(
    A_raw               = A_raw,
    A_adj               = A_adj_int,
    A_adj_continuous    = A_adj,
    E                   = E,
    signed_slack        = signed_slack,
    theta_phase1        = theta_phase1,
    norm_E              = norm(E, "F"),
    row_qp_status       = row_qp_status,
    failed_rows         = failed_rows,
    feasible_continuous = feasible_continuous,
    feasible_integer    = if (all(feasible_continuous)) 
                            feasible_integer else rep(FALSE, P)
  )
}

A_adj <- adjust_allocation_nonneg(A_raw, V_counts, tol = 1e-6)


## alternating adjustment 
alternating_adjust <- function(A_raw, V_counts, 
                                lambda    = 1.0,
                                max_iter  = 20,
                                tol       = 1e-6) {
  
  J <- nrow(A_raw); K <- ncol(A_raw); P <- ncol(V_counts)
  n_j <- rowSums(A_raw)
  Y   <- sweep(V_counts, 1, n_j, "/")
  n_k <- colSums(A_raw)
  
  # Initialise Theta at naive estimate
  B           <- t(sweep(A_raw, 2, n_k, "/"))
  Theta       <- B %*% Y
  # Project onto simplex row by row
  Theta       <- t(apply(Theta, 1, function(x) pmax(x,0)/sum(pmax(x,0))))
  
  A_current   <- A_raw
  E_current   <- matrix(0, J, K)
  obj_history <- numeric(max_iter)
  
  for (iter in 1:max_iter) {
    
    cat("Iteration", iter, "\n")
    
    # --- Step A: fix Theta, solve for E row by row ---
    # For each row j:
    # min ||e_j||^2
    # s.t. Theta' e_j = v_j - A_current[j,] %*% Theta  (residual)
    #      1' e_j = 0
    #      e_j >= -A_current[j,]
    
    E_new <- matrix(0, J, K)
    
    for (j in 1:J) {
      # Current residual for this row
      r_j <- V_counts[j,] - as.vector(A_current[j,] %*% Theta)
      
      if (sum(abs(r_j)) < tol) next
      
      C <- rbind(
        Matrix::Matrix(t(Theta), sparse = TRUE),     # P x K
        Matrix::Matrix(t(rep(1,K)), sparse = TRUE)   # 1 x K
      )
      l <- c(r_j, 0)
      u <- c(r_j, 0)
      
      # Lower bound: e_j >= -A_current[j,]
      C   <- rbind(C, Matrix::Diagonal(K))
      l   <- c(l, -A_current[j,])
      u   <- c(u, rep(Inf, K))
      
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
          polishing   = TRUE
        )
      )
      
      res <- prob@Solve()
  
      if (res$info$status %in% c("solved", "solved_inaccurate")) {
        E_new[j,] <- res$x
      } else {
        cat("  Row", j, "infeasible at iteration", iter, "\n")
      }
    }
    
    A_current <- A_raw + E_new
    E_current <- E_new
    
    # --- Step B: fix A_current, solve for Theta ---
    # Relaxed QP: min lambda ||Theta - Theta_naive||_F^2 
    #                 + ||D_n^{1/2}(A Theta - Y)||_F^2
    # subject to simplex + non-negativity
    
    B_current   <- t(sweep(A_current, 2, colSums(A_current), "/"))
    Theta_naive <- B_current %*% Y
    Theta_naive <- t(apply(Theta_naive, 1, 
                           function(x) pmax(x,0)/sum(pmax(x,0))))
    
    KP  <- K * P
    n_k_current <- colSums(A_current)
    W_k <- Matrix::kronecker(Matrix::Diagonal(P),
                              Matrix::Diagonal(x=n_k_current))
    
    A_wtd <- sweep(A_current, 1, sqrt(n_j), "*")
    fwd   <- Matrix::kronecker(Matrix::Diagonal(P),
                                Matrix::Matrix(A_wtd, sparse=TRUE))
    Y_wtd_vec <- as.vector(sweep(Y, 1, sqrt(n_j), "*"))
    
    theta_naive_vec <- as.vector(Theta_naive)
    
    Pmat <- 2 * (lambda * W_k + Matrix::t(fwd) %*% fwd)
    qvec <- -2 * as.vector(lambda * W_k %*% theta_naive_vec +
                             Matrix::t(fwd) %*% Y_wtd_vec)
    
    simplex <- Matrix::kronecker(
      Matrix::Diagonal(K),
      Matrix::t(Matrix::Matrix(rep(1, P), P, 1))   # was: t(Matrix(rep(1,P), 1, P)) ⊗ Diagonal(K)
    )
    
    A_con <- rbind(simplex, Matrix::Diagonal(KP))
    l_con <- c(rep(1, K), rep(0, KP))
    u_con <- c(rep(1, K), rep(1, KP))
    
    prob_theta <- osqp::osqp(
      P    = Pmat,
      q    = qvec,
      A    = A_con,
      l    = l_con,
      u    = u_con,
      pars = osqp::osqpSettings(
        verbose  = FALSE,
        eps_abs  = 1e-8,
        eps_rel  = 1e-8,
        max_iter = 10000,
        polishing   = TRUE
      )
    )
    
    res_theta  <- prob_theta@Solve()
    Theta      <- matrix(res_theta$x, nrow=K, ncol=P)
    
    # --- Convergence check ---
    fwd_resid  <- V_counts - A_current %*% Theta
    obj        <- norm(E_current, "F")^2 + 
                  lambda * norm(Theta - Theta_naive, "F")^2
    obj_history[iter] <- obj
    
    cat("  ||E||_F:", round(norm(E_current,"F"), 6),
        "  fwd resid:", round(norm(fwd_resid,"F"), 4),
        "  obj:", round(obj, 6), "\n")
    
    if (iter > 1 && abs(obj_history[iter] - obj_history[iter-1]) < tol) {
      cat("Converged at iteration", iter, "\n")
      break
    }
  }
  
  list(
    A_adj        = A_current,
    E            = E_current,
    Theta        = Theta,
    fwd_resid    = V_counts - A_current %*% Theta,
    obj_history  = obj_history[1:iter],
    norm_E       = norm(E_current, "F"),
    norm_resid   = norm(V_counts - A_current %*% Theta, "F")
  )
}


A_adj <- alternating_adjust(A_raw, V_counts, tol = 1e-6)

alternating_adjust_v2 <- function(A_raw, V_counts,
                                   lambda   = 1.0,
                                   mu       = 10.0,   # penalty for E-step fit
                                   max_iter = 50,
                                   tol      = 1e-6) {

  J <- nrow(A_raw); K <- ncol(A_raw); P <- ncol(V_counts)
  n_j <- rowSums(A_raw)
  Y   <- sweep(V_counts, 1, n_j, "/")

  # Freeze naive estimate at initial A - never update this
  n_k         <- colSums(A_raw)
  B_init      <- t(sweep(A_raw, 2, n_k, "/"))
  Theta_naive <- B_init %*% Y
  Theta_naive <- t(apply(Theta_naive, 1,
                         function(x) pmax(x, 0) / sum(pmax(x, 0))))

  cat("Initial naive estimate fixed as reference.\n\n")

  Theta     <- Theta_naive
  A_current <- A_raw
  KP        <- K * P

  obj_history <- numeric(max_iter)

  # Joint objective: ||A_current - A_raw||_F^2 + lambda*||Theta - Theta_naive||_F^2
  joint_obj <- function(A_c, Theta) {
    norm(A_c - A_raw, "F")^2 + lambda * norm(Theta - Theta_naive, "F")^2
  }

  for (iter in 1:max_iter) {

    # --- Step A: fix Theta, update E row-by-row via QP
    # min  ||e_j||^2 + mu * ||v_j - (A_raw[j,] + e_j) Theta||^2
    # s.t. 1'e_j = 0,  e_j >= -A_raw[j,]
    #
    # Expanding: r0_j = V_counts[j,] - A_raw[j,] %*% Theta
    # Objective = e'(I + mu * t(Theta) %*% Theta)e - 2*mu*(Theta %*% r0_j)'e + const
    #
    # TtT = t(Theta) %*% Theta is K x K  <-- FIXED (was Theta %*% t(Theta) = P x P)

    TtT <- Matrix::Matrix(Theta %*% t(Theta), sparse = TRUE)  # K×K

    E_new <- matrix(0, J, K)

    for (j in 1:J) {
      r0_j <- as.vector(V_counts[j, ] - A_raw[j, ] %*% Theta)

      if (sum(abs(r0_j)) < tol) next

      # QP objective: e'(I + mu*TtT)e - 2*mu*(Theta %*% r0_j)'e
      # Pmat = 2*(I + mu*TtT),  qvec = -2*mu*Theta %*% r0_j
      Pmat_j <- 2 * (Matrix::Diagonal(K) + Matrix::Matrix(mu * TtT, sparse = TRUE))
      qvec_j <- as.vector(-2 * mu * (Theta %*% r0_j))  # K-vector

      C <- rbind(
        Matrix::Matrix(rep(1, K), nrow = 1, sparse = TRUE),  # 1'e_j = 0
        Matrix::Diagonal(K)                                    # e_j >= -A_raw[j,]
      )
      l <- c(0,           -A_raw[j, ])
      u <- c(0,  rep(Inf, K))

      prob <- osqp::osqp(
        P    = Pmat_j,
        q    = qvec_j,
        A    = C,
        l    = l,
        u    = u,
        pars = osqp::osqpSettings(
          verbose  = FALSE,
          eps_abs  = 1e-9,
          eps_rel  = 1e-9,
          polishing   = TRUE
        )
      )

      res <- prob@Solve()

      if (res$info$status %in% c("solved", "solved_inaccurate")) {
        E_new[j,] <- res$x
      } else {
        cat("  Row", j, "infeasible at iteration", iter, "\n")
      }
    }
    
    A_current <- A_raw + E_new
    E_current <- E_new
    
    # --- Step B: fix A_current, update Theta
    # min  lambda*||theta - theta_naive||^2 + ||D^{1/2}(A_current theta - y)||^2
    # s.t. theta >= 0, row-sums = 1
    # Vectorised column-major: vec(Theta) length KP

    A_wtd <- sweep(A_current, 1, sqrt(n_j), "*")   # J x K, row-weighted

    # Kronecker fwd: JP x KP  s.t. fwd %*% vec(Theta) = vec(D^{1/2} A_current Theta)
    fwd <- Matrix::kronecker(
      Matrix::Diagonal(P),
      Matrix::Matrix(A_wtd, sparse = TRUE)
    )

    Y_wtd_vec       <- as.vector(sweep(Y, 1, sqrt(n_j), "*"))
    theta_naive_vec <- as.vector(Theta_naive)

    Pmat_th <- 2 * (lambda * Matrix::Diagonal(KP) +
                    Matrix::t(fwd) %*% fwd)
    qvec_th <- -2 * (lambda * theta_naive_vec +
                     as.vector(Matrix::t(fwd) %*% Y_wtd_vec))

    # Simplex: row k of Theta spans indices k, k+K, k+2K, ..., k+(P-1)*K
    simplex_i <- rep(1:K, each = P)
    simplex_j <- unlist(lapply(1:K, function(k) k + (0:(P - 1)) * K))
    simplex   <- Matrix::sparseMatrix(i = simplex_i, j = simplex_j,
                                      x = 1, dims = c(K, KP))

    A_con <- rbind(simplex, Matrix::Diagonal(KP))
    l_con <- c(rep(1, K), rep(0, KP))
    u_con <- c(rep(1, K), rep(1, KP))
    
    prob_theta <- osqp::osqp(
      P    = Pmat_th,
      q    = qvec_th,
      A    = A_con,
      l    = l_con,
      u    = u_con,
      pars = osqp::osqpSettings(
        verbose  = FALSE,
        eps_abs  = 1e-8,
        eps_rel  = 1e-8,
        max_iter = 10000,
        polishing   = TRUE
      )
    )
    
    res_theta  <- prob_theta@Solve()
    Theta      <- matrix(res_theta$x, nrow=K, ncol=P)
    
    # --- Diagnostics ---
    obj               <- joint_obj(A_current, Theta)
    obj_history[iter] <- obj
    fwd_resid_norm    <- norm(V_counts - A_current %*% Theta, "F")

    cat(sprintf(
      "Iter %2d | obj: %12.4f | ||E||_F: %9.4f | ||dTheta||_F: %8.6f | fwd resid: %9.4f\n",
      iter, obj, norm(E_new, "F"),
      norm(Theta - Theta_naive, "F"), fwd_resid_norm
    ))

    if (iter > 1) {
      delta <- obj_history[iter - 1] - obj_history[iter]
      if (delta < -tol)
        cat(sprintf("  WARNING: objective increased by %.6f\n", -delta))
      if (abs(delta) < tol) {
        cat("Converged at iteration", iter, "\n")
        break
      }
    }
  }

  list(
    A_adj        = A_current,
    E            = E_new,
    Theta        = Theta,
    Theta_naive  = Theta_naive,
    fwd_resid    = V_counts - A_current %*% Theta,
    obj_history  = obj_history[seq_len(iter)],
    norm_E       = norm(E_new, "F"),
    norm_resid   = fwd_resid_norm
  )
}

A_adj <- alternating_adjust_v2(A_raw, V_counts, tol = 1e-6)

alternating_adjust_v3 <- function(A_raw, V_counts,
                                   lambda   = 1.0,
                                   max_iter = 50,
                                   tol      = 1e-6) {

  J <- nrow(A_raw); K <- ncol(A_raw); P <- ncol(V_counts)
  n_j <- rowSums(A_raw)
  Y   <- sweep(V_counts, 1, n_j, "/")

  n_k         <- colSums(A_raw)
  B_init      <- t(sweep(A_raw, 2, n_k, "/"))
  Theta_naive <- B_init %*% Y
  Theta_naive <- t(apply(Theta_naive, 1,
                         function(x) pmax(x, 0) / sum(pmax(x, 0))))

  cat("Initial naive estimate fixed as reference.\n\n")

  Theta       <- Theta_naive
  KP          <- K * P
  obj_history <- numeric(max_iter)

  # Closed-form E given Theta:
  # For each row j, e_j* = argmin ||e||² s.t. 1'e=0, e >= -A_raw[j,]
  # ignoring the fit term -- but that leads back to e=0.
  # Instead: e_j* = projection of residual onto Theta column space
  # i.e. A_current[j,] = A_raw[j,] + E_j where E_j absorbs as much
  # of the residual V_counts[j,] - A_raw[j,] %*% Theta as possible
  # via: e_j = Theta (Theta'Theta)^{-1} r_j  (least-norm solution)
  # subject to bounds -- we keep this as a light QP but NOW the
  # Theta-step uses A_current built from the best E.

  # mu is now implicit: E is determined entirely by fit, no ||E|| penalty.
  # Regularisation comes only from lambda*||Theta - Theta_naive|| in Step B.
  compute_E <- function(Theta) {
    # Theta is K x P; r_j is P-vector; e_j is K-vector
    # least-norm: e_j = Theta (t(Theta) %*% Theta)^{-1} r_j
    TtT_reg <- t(Theta) %*% Theta + 1e-6 * diag(P)   # P x P
    E <- matrix(0, J, K)
    for (j in 1:J) {
      r_j <- as.vector(V_counts[j, ] - A_raw[j, ] %*% Theta)  # P-vector
      if (sum(abs(r_j)) < tol) next
      e_unconstrained <- as.vector(Theta %*% solve(TtT_reg, r_j))  # K-vector
      e_unconstrained <- e_unconstrained - mean(e_unconstrained)    # enforce 1'e=0
      E[j, ] <- pmax(e_unconstrained, -A_raw[j, ])
    }
    E
  }

  for (iter in 1:max_iter) {

    # --- Step A: best E given Theta (closed-form + clipping) ---
    E_new     <- compute_E(Theta)
    A_current <- A_raw + E_new

    # --- Step B: best Theta given A_current ---
    A_wtd <- sweep(A_current, 1, sqrt(n_j), "*")

    fwd <- Matrix::kronecker(
      Matrix::Diagonal(P),
      Matrix::Matrix(A_wtd, sparse = TRUE)
    )

    Y_wtd_vec       <- as.vector(sweep(Y, 1, sqrt(n_j), "*"))
    theta_naive_vec <- as.vector(Theta_naive)

    Pmat_th <- 2 * (lambda * Matrix::Diagonal(KP) +
                    Matrix::t(fwd) %*% fwd)
    qvec_th <- -2 * (lambda * theta_naive_vec +
                     as.vector(Matrix::t(fwd) %*% Y_wtd_vec))

    simplex_i <- rep(1:K, each = P)
    simplex_j <- unlist(lapply(1:K, function(k) k + (0:(P - 1)) * K))
    simplex   <- Matrix::sparseMatrix(i = simplex_i, j = simplex_j,
                                      x = 1, dims = c(K, KP))

    A_con <- rbind(simplex, Matrix::Diagonal(KP))
    l_con <- c(rep(1, K), rep(0, KP))
    u_con <- c(rep(1, K), rep(Inf, KP))

    prob_theta <- osqp::osqp(
      P    = Pmat_th,
      q    = qvec_th,
      A    = A_con,
      l    = l_con,
      u    = u_con,
      pars = osqp::osqpSettings(
        verbose   = FALSE,
        eps_abs   = 1e-8,
        eps_rel   = 1e-8,
        max_iter  = 10000,
        polishing = TRUE
      )
    )

    res_theta <- prob_theta@Solve()
    Theta     <- matrix(res_theta$x, nrow = K, ncol = P)

    # --- Diagnostics ---
    fwd_resid_norm    <- norm(V_counts - A_current %*% Theta, "F")
    obj               <- norm(E_new, "F")^2 +
                         lambda * norm(Theta - Theta_naive, "F")^2
    obj_history[iter] <- obj

    cat(sprintf(
      "Iter %2d | obj: %12.4f | ||E||_F: %9.4f | ||dTheta||_F: %8.6f | fwd resid: %9.4f\n",
      iter, obj, norm(E_new, "F"),
      norm(Theta - Theta_naive, "F"), fwd_resid_norm
    ))

    if (iter > 1) {
      delta <- obj_history[iter - 1] - obj_history[iter]
      if (delta < -tol)
        cat(sprintf("  WARNING: objective increased by %.6f\n", -delta))
      if (abs(delta) < tol) {
        cat("Converged at iteration", iter, "\n")
        break
      }
    }
  }

  list(
    A_adj        = A_current,
    E            = E_new,
    Theta        = Theta,
    Theta_naive  = Theta_naive,
    fwd_resid    = V_counts - A_current %*% Theta,
    obj_history  = obj_history[seq_len(iter)],
    norm_E       = norm(E_new, "F"),
    norm_resid   = fwd_resid_norm
  )
}

A_adj <- alternating_adjust_v3(A_raw, V_counts, tol = 1e-6)

estimate_theta_and_E <- function(A_raw, V_counts, lambda = 0.01) {
  J <- nrow(A_raw); K <- ncol(A_raw); P <- ncol(V_counts)
  KP <- K * P

  # Naive Theta
  n_k         <- colSums(A_raw)
  Theta_naive <- t(sweep(A_raw, 2, pmax(n_k, 1e-9), "/")) %*%
                 sweep(V_counts, 1, rowSums(V_counts), "/")
  Theta_naive <- t(apply(Theta_naive, 1,
                         function(x) pmax(x, 0) / sum(pmax(x, 0))))

  # Step 1: find best Theta given A_raw (ignore E for now)
  # min lambda*||Theta - Theta_naive||^2 + ||A_raw Theta - V_counts||^2
  # s.t. Theta >= 0, row sums = 1
  n_j <- rowSums(A_raw)

  fwd <- Matrix::kronecker(
    Matrix::Diagonal(P),
    Matrix::Matrix(A_raw, sparse = TRUE)
  )  # JP x KP

  v_vec           <- as.vector(V_counts)
  theta_naive_vec <- as.vector(Theta_naive)

  Pmat <- 2 * (lambda * Matrix::Diagonal(KP) + Matrix::t(fwd) %*% fwd)
  qvec <- -2 * (lambda * theta_naive_vec + as.vector(Matrix::t(fwd) %*% v_vec))

  simplex <- Matrix::sparseMatrix(
    i    = rep(1:K, each = P),
    j    = unlist(lapply(1:K, function(k) k + (0:(P - 1)) * K)),
    x    = 1,
    dims = c(K, KP)
  )

  A_con <- rbind(simplex, Matrix::Diagonal(KP))
  l_con <- c(rep(1, K), rep(0, KP))
  u_con <- c(rep(1, K), rep(Inf, KP))

  res_theta <- osqp::osqp(
    P    = Pmat, q = qvec, A = A_con, l = l_con, u = u_con,
    pars = osqp::osqpSettings(verbose = FALSE, eps_abs = 1e-9,
                              eps_rel = 1e-9, max_iter = 20000,
                              polishing = TRUE)
  )@Solve()

  Theta <- matrix(res_theta$x, nrow = K, ncol = P)
  colnames(Theta) <- colnames(V_counts)

  # Step 2: given Theta, find minimal E s.t. (A_raw + E) Theta = V_counts
  # i.e. E Theta = R  where R = V_counts - A_raw %*% Theta  (residual)
  # For each row j: min ||e_j||^2  s.t.  Theta' e_j = r_j
  #                                       e_j >= -A_raw[j,]
  # This is a small QP per row (K vars, P equality constraints)
  R <- V_counts - A_raw %*% Theta   # J x P -- residual matrix

  cat(sprintf("Residual norm before E adjustment: %.4f\n", norm(R, "F")))
  cat(sprintf("Max abs residual row: %.4f\n", max(rowSums(abs(R)))))

  E <- matrix(0, J, K)

  ###TtT <- Matrix::Matrix(t(Theta) %*% Theta + 1e-10 * diag(K), sparse = TRUE)

  for (j in 1:J) {
    r_j <- as.vector(R[j, ])
    if (sum(abs(r_j)) < 1e-6) next

    # min e'e  s.t.  Theta' e = r_j,  e >= -A_raw[j,]
    # Pmat = 2I,  qvec = 0
    # Constraints: [Theta'; I] e  in  [r_j, -A_raw[j,]] x [r_j, Inf]
    C <- rbind(
      Matrix::Matrix(t(Theta), sparse = TRUE),  # P x K equality
      Matrix::Diagonal(K)                        # lower bound
    )
    l <- c(r_j,          -A_raw[j, ])
    u <- c(r_j, rep(Inf,  K))

    prob <- osqp::osqp(
      P    = 2 * Matrix::Diagonal(K),
      q    = rep(0, K),
      A    = C,
      l    = l,
      u    = u,
      pars = osqp::osqpSettings(verbose = FALSE, eps_abs = 1e-9,
                                eps_rel = 1e-9, max_iter = 20000,
                                polishing = TRUE)
    )

    res_e <- prob@Solve()

    if (res_e$info$status %in% c("solved", "solved_inaccurate")) {
      E[j, ] <- res_e$x
    } else {
      cat(sprintf("  Row %d: %s (resid norm %.4f)\n",
                  j, res_e$info$status, sum(abs(r_j))))
    }
  }

  A_adj     <- A_raw + E
  fwd_resid <- V_counts - A_adj %*% Theta

  cat(sprintf("\nResidual norm after E adjustment: %.6f\n", norm(fwd_resid, "F")))
  cat(sprintf("||E||_F: %.4f\n", norm(E, "F")))
  cat(sprintf("Theta status: %s\n", res_theta$info$status))

  list(
    Theta       = Theta,
    Theta_naive = Theta_naive,
    E           = E,
    A_adj       = A_adj,
    fwd_resid   = fwd_resid,
    norm_E      = norm(E, "F"),
    norm_resid  = norm(fwd_resid, "F")
  )
}

A_adj <- estimate_theta_and_E(A_raw, V_counts)

## check that A_adj rowsums equal rowsum(V_counts)
all.equal(rowSums(A_adj$A_adj), rowSums(V_counts))
any(A_adj$A_adj < -1e-6)  # should be FALSE
any(A_adj$Theta < -1e-6)  # should be FALSE
apply(A_adj$Theta, 1, sum)  # should be all 1s
summary(as.vector(A_adj$E))
hist(as.vector(A_adj$fwd_resid), breaks = 50, main = "Distribution of E entries")


A_adj2 <- estimate_theta_and_E(A_adj$A_adj, V_counts)
all.equal(rowSums(A_adj2$A_adj), rowSums(V_counts))
any(A_adj2$A_adj < -1e-6)  # should be FALSE
any(A_adj2$Theta < -1e-6)  # should be FALSE
apply(A_adj2$Theta, 1, sum)  # should be all 1s
summary(as.vector(A_adj2$E))
hist(as.vector(A_adj2$fwd_resid), breaks = 50, main = "Distribution of E entries")

A_adj3 <- estimate_theta_and_E(A_adj2$A_adj, V_counts)
all.equal(rowSums(A_adj3$A_adj), rowSums(V_counts))
any(A_adj3$A_adj < -1e-6)  # should be FALSE
any(A_adj3$Theta < -1e-6)  # should be FALSE
apply(A_adj3$Theta, 1, sum)  # should be all 1s
summary(as.vector(A_adj3$E))
hist(as.vector(A_adj3$fwd_resid), breaks = 50, main = "Distribution of E entries")

E <- A_adj3$A_adj - A_raw
