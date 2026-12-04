# project proportional allocation estimator onto the feasible set of allocations

library(tidyverse)
library(here)

load(here("data/t_wentworth_mat.RData"))
ymat0 <- as.matrix(y |> select(starts_with("per_")))
ymat <- apply(ymat0, 1, function(x) x / sum(x))
ymat <- t(ymat)
dimnames(ymat)[[1]] <- y$pp_nm

V_counts <- y |> 
  select(IND,GRN,ON,LP,ALP,Teal,INF) |>
  as.matrix()

## this gets picked up by adjust_bad_rows_A.R
## we read back output
load(here("data/t_wentworth_mat_adjusted.RData"))
A_tilde <- res$A_star
A_tilde[A_tilde < .Machine$double.eps] <- 0
A <- A_tilde / rowSums(A_tilde)
A_star <- A
B <- t(A_tilde) / rowSums(t(A_tilde))

Theta_naive <- B%*%ymat

n_j    <- rowSums(V_counts)                    # total votes per polling place (length 63)
n_k <- colSums(A_tilde)                    # total voters per SA1 (length K)
V_totals <- colSums(A_tilde)

library(CVXR)
library(Matrix)

project_to_manifold <- function(A_star, V_counts, Y, Theta_naive,
                                distance = c("kl", "l2", "forward_kl"),
                                tol = 1e-8) {
  distance <- match.arg(distance)
  J <- nrow(A_star); K <- ncol(A_star); P <- ncol(V_counts)

  # SA1 total voters (row sums of the K x P count matrix we want)
  # V_totals is a K-vector: total votes cast in each SA1
  # N_naive[k,p] = Theta_naive[k,p] * V_totals[k]

  cat("Projecting in count space\n")
  cat("  Distance:", distance, "  K =", K, "  J =", J, "  P =", P, "\n\n")

  # Variable: N (K x P), non-negative proportion of SA1 k's voters in category p
  Theta <- Variable(c(K, P), nonneg = TRUE)

  # Row totals fixed to SA1 population (pins the simplex)
  One <- Constant(matrix(1,K,1))
  tots <- sum_entries(Theta, axis = 1) == One

  Epsilon <- Constant(matrix(1e-8, J, P))  # small constant to avoid log(0)

  # Forward constraint: A_star %*% Theta = Y  (exact, in proportion space)
  fwd  <- A_star %*% Theta
  fwd_constraint <- abs(Y - fwd) <= Epsilon
  fwd_constraint_exact <- fwd == Y
  resid <- fwd - Y

  obj <- switch(distance,
    l2 = sum_squares(Theta - Theta_naive),
    kl = {
      eps <- 1e-10
      -sum(entr(Theta)) - sum(multiply(Theta, log(Theta_naive + eps)))
    },
    forward_kl = {
      eps <- 1e-10
      -sum(multiply(Theta_naive, log(Theta + eps)))
    }
  )

  prob   <- Problem(Minimize(obj), list(fwd_constraint,tots))
  result <- tryCatch(
    solve(prob, solver = "SCS", eps = 1e-8, verbose = TRUE, max_iter = 1E5),
    error = function(e) {
      message("CVXOPT failed, trying CLARABEL...")
      solve(prob, solver = "CLARABEL")
    }
  )

  cat("Solver status:", result$status, "\n")
  if (!result$status %in% c("optimal", "optimal_inaccurate", "user_limit")) {
    cat("Projection failed\n"); return(NULL)
  }
  Theta_feasible     <- pmax(result$getValue(Theta), 0)
  yhat <- A_star %*% Theta_feasible
  resid <- Y - yhat

  ## now insist on solving forward model exactly, and find the closest point on that manifold to the KL projection
  obj2 <- switch(distance,
    l2 = sum_squares(Theta - Theta_feasible),
    kl = {
      eps <- 1e-10
      -sum(entr(Theta)) - sum(multiply(Theta, log(Theta_feasible + eps)))
    },
    forward_kl = {
      eps <- 1e-10
      -sum(multiply(Theta_feasible, log(Theta + eps)))
    }
  )
  prob2 <- Problem(Minimize(obj2), list(fwd_constraint_exact, tots))
  result2 <- tryCatch(
    solve(prob2, solver = "SCS", eps = 1e-18, max_iters = 50000),
    error = function(e) {
      message("SCS failed, trying CLARABEL...")
      solve(prob2, solver = "CLARABEL")
    }
  )
  cat("Solver status:", result2$status, "\n")
  if (!result2$status %in% c("optimal", "optimal_inaccurate")) {
    cat("Projection failed\n"); return(NULL)
  }

  Theta_proj     <- pmax(result2$getValue(Theta), 0)
  yhat <- A_star %*% Theta_proj
  resid <- Y - yhat
  print(max(abs(resid)))

  l2_dist <- sqrt(sum((Theta_proj - Theta_naive)^2))
  kl_dist <- sum(Theta_naive * log((Theta_naive + 1e-10) / (Theta_proj + 1e-10)))

  list(
    Theta_proj = Theta_proj,
    fwd_resid  = resid,
    status     = result2$status,
    obj_val    = result2$value,
    l2_dist    = l2_dist,
    kl_dist    = kl_dist
  )
}

res_l2 <- project_to_manifold(A_star, V_counts, Y, Theta_naive,
                                distance = "l2",
                                tol = 1e-8)

res_kl <- project_to_manifold(A_star, V_counts, Y, Theta_naive,
                                distance = "kl",
                                tol = 1e-8)

res_forward_kl <- project_to_manifold(A_star, V_counts, Y, Theta_naive,
                                distance = "forward_kl",
                                tol = 1e-8)

save(
  res_l2, res_kl, res_forward_kl,
  file = here("data/wentworth_projection_PRAE_results.RData")
)

# --- Compare all three distances ---
compare_projections <- function(A_star, V_counts, Y, Theta_naive) {
  
  distances <- c("l2", "kl", "forward_kl")
  results   <- list(res_l2, res_kl, res_forward_kl)
  names(results) <- distances
  
  # Summary comparison
  cat("\n\nSummary comparison:\n")
  cat(sprintf("%-15s %12s %12s %12s\n",
              "Metric", "L2", "KL (rev)", "KL (fwd)"))
  cat(rep("-", 55), "\n")
  
  metrics <- c("l2_dist", "kl_dist", "obj_val")
  for (m in metrics) {
    vals <- sapply(results, function(r) if(!is.null(r)) round(r[[m]], 6) else NA)
    cat(sprintf("%-15s %12.6f %12.6f %12.6f\n", m, vals[1], vals[2], vals[3]))
  }
  
  # Correlation between projections
  if (!any(sapply(results, is.null))) {
    cat("\nCorrelation of projected estimates:\n")
    theta_mat <- do.call(cbind, lapply(results, function(r)
      as.vector(r$Theta_proj)))
    colnames(theta_mat) <- distances
    print(round(cor(theta_mat), 4))
  }
  
  invisible(results)
}

compare_projections(A_star, ymat, V_counts, Theta_naive)




## try with counts --------------------------------------------------------
project_to_manifold_counts <- function(A_star, n_k, V_counts, Y, Theta_naive,
                                distance = c("kl", "l2", "forward_kl"),
                                tol = 1e-8) {
  distance <- match.arg(distance)
  J <- nrow(A_star); K <- ncol(A_star); P <- ncol(V_counts)

  # SA1 total voters (row sums of the K x P count matrix we want)
  # V_totals is a K-vector: total votes cast in each SA1
  # N_naive[k,p] = Theta_naive[k,p] * V_totals[k]

  cat("Projecting in count space\n")
  cat("  Distance:", distance, "  K =", K, "  J =", J, "  P =", P, "\n\n")

  # Variable: N (K x P), non-negative proportion of SA1 k's voters in category p
  Theta <- Variable(c(K, P), nonneg = TRUE)

  # weights
  w <- Constant(matrix(n_k, nrow = K, ncol = 1))  # K x 1 counts per SA1
  w_row <- matrix(n_k,nrow = 1)

  # Row totals fixed to SA1 population (pins the simplex)
  One <- Constant(matrix(1,K,1))
  tots <- sum_entries(Theta, axis = 1) == One

  Epsilon <- Constant(matrix(1e-8, J, P))  # small constant to avoid log(0)

  # Forward constraint: A_star %*% Theta = Y  (exact, in proportion space)
  fwd  <- A_star %*% Theta
  fwd_constraint <- abs(Y - fwd) <= Epsilon
  fwd_constraint_exact <- fwd == Y
  resid <- fwd - Y

  obj <- switch(distance,
    l2 = sum_squares(
      multiply(
        sqrt(w) %*% matrix(1,1,P), 
        Theta - Theta_naive)
      ),
    kl = {
      eps <- 1e-10
      sum(
        multiply(matrix(n_k, K, P),               # K x P matrix of weights
           -entr(Theta) - 
           multiply(Theta, log(Theta_naive + 1e-10)))
      )
    },
    forward_kl = {
      eps <- 1e-10
      sum(
        multiply(matrix(n_k, K, P),               # K x P matrix of weights
           -sum(multiply(Theta_naive, log(Theta + 1e-10))))
      )
    }
  )

  prob   <- Problem(Minimize(obj), list(fwd_constraint,tots))
  result <- tryCatch(
    solve(prob, solver = "SCS", eps = 1e-8, verbose = TRUE, max_iter = 1E5),
    error = function(e) {
      message("CVXOPT failed, trying CLARABEL...")
      solve(prob, solver = "CLARABEL")
    }
  )

  cat("Solver status:", result$status, "\n")
  if (!result$status %in% c("optimal", "optimal_inaccurate", "user_limit")) {
    cat("Projection failed\n"); return(NULL)
  }
  Theta_feasible     <- pmax(result$getValue(Theta), 0)
  yhat <- A_star %*% Theta_feasible
  resid <- Y - yhat

  ## now insist on solving forward model exactly, and find the closest point on that manifold to the KL projection
  obj2 <- switch(distance,
    l2 = sum_squares(
      multiply(
        sqrt(w) %*% matrix(1,1,P), 
        Theta - Theta_feasible)
      ),
   kl = {
      eps <- 1e-10
      sum(
        multiply(matrix(n_k, K, P),               # K x P matrix of weights
           -entr(Theta) - 
           multiply(Theta, log(Theta_feasible + 1e-10)))
      )
    },
    forward_kl = {
      eps <- 1e-10
      sum(
        multiply(matrix(n_k, K, P),               # K x P matrix of weights
           -sum(multiply(Theta_feasible, log(Theta + 1e-10))))
      )
    }
  )

  prob2 <- Problem(Minimize(obj2), list(fwd_constraint_exact, tots))
  result2 <- tryCatch(
    solve(prob2, solver = "SCS", eps = 1e-18, max_iters = 50000),
    error = function(e) {
      message("SCS failed, trying CLARABEL...")
      solve(prob2, solver = "CLARABEL")
    }
  )
  cat("Solver status:", result2$status, "\n")
  if (!result2$status %in% c("optimal", "optimal_inaccurate")) {
    cat("Projection failed\n"); return(NULL)
  }

  Theta_proj     <- pmax(result2$getValue(Theta), 0)
  yhat <- A_star %*% Theta_proj
  resid <- Y - yhat
  print(max(abs(resid)))

  l2_dist <- sqrt(sum((Theta_proj - Theta_naive)^2))
  kl_dist <- sum(Theta_naive * log((Theta_naive + 1e-10) / (Theta_proj + 1e-10)))

  list(
    Theta_proj = Theta_proj,
    fwd_resid  = resid,
    status     = result2$status,
    obj_val    = result2$value,
    l2_dist    = l2_dist,
    kl_dist    = kl_dist
  )
}
project_to_manifold_counts <- function(A_star, n_k, V_counts, Y, Theta_naive,
                                distance = c("kl", "l2", "forward_kl"),
                                tol = 1e-8) {
  distance <- match.arg(distance)
  J <- nrow(A_star); K <- ncol(A_star); P <- ncol(V_counts)

  # SA1 total voters (row sums of the K x P count matrix we want)
  # V_totals is a K-vector: total votes cast in each SA1
  N_naive = Theta_naive * n_k
  N_naive = N_naive/rowSums(N_naive) * n_k

  cat("Projecting in count space\n")
  cat("  Distance:", distance, "  K =", K, "  J =", J, "  P =", P, "\n\n")

  # Variable: N (K x P), non-negative proportion of SA1 k's voters in category p
  N <- Variable(c(K, P), nonneg = TRUE)

  # Row totals fixed to SA1 population (pins the simplex)
  Slack <- Constant(matrix(2, K, 1))
  tots <- abs(sum_entries(N, axis = 1) - n_k) <= Slack

  Epsilon <- Constant(matrix(2, J, P))  # small constant to avoid log(0)

  # Forward constraint: A_star %*% Theta = Y  (exact, in proportion space)
  fwd  <- A_star %*% N
  fwd_constraint <- abs(V_counts - fwd) <= Epsilon
  fwd_constraint_exact <- fwd == V_counts
  resid <- fwd - Y

  obj <- switch(distance,
    l2 = sum_squares(
        N - N_naive
      ),
    kl = {
      eps <- 1e-10
      -sum(-entr(N) - multiply(N, log(N_naive + 1e-10)))
    },
    forward_kl = {
      eps <- 1e-10
      -sum(multiply(N_naive, log(N + 1e-10)))
    }
  )

  prob   <- Problem(Minimize(obj), list(fwd_constraint_exact,tots))
  result <- tryCatch(
    solve(prob, eps = 1e-8, verbose = TRUE, max_iter = 1E5),
    error = function(e) {
      message("CVXOPT failed, trying CLARABEL...")
      solve(prob, solver = "CLARABEL")
    }
  )

  cat("Solver status:", result$status, "\n")
  if (!result$status %in% c("optimal", "optimal_inaccurate", "user_limit")) {
    cat("Projection failed\n"); return(NULL)
  }
  Theta_feasible     <- pmax(result$getValue(Theta), 0)
  yhat <- A_star %*% Theta_feasible
  resid <- Y - yhat

  ## now insist on solving forward model exactly, and find the closest point on that manifold to the KL projection
  obj2 <- switch(distance,
    l2 = sum_squares(
      multiply(
        sqrt(w) %*% matrix(1,1,P), 
        Theta - Theta_feasible)
      ),
   kl = {
      eps <- 1e-10
      sum(
        multiply(matrix(n_k, K, P),               # K x P matrix of weights
           -entr(Theta) - 
           multiply(Theta, log(Theta_feasible + 1e-10)))
      )
    },
    forward_kl = {
      eps <- 1e-10
      sum(
        multiply(matrix(n_k, K, P),               # K x P matrix of weights
           -sum(multiply(Theta_feasible, log(Theta + 1e-10))))
      )
    }
  )

  prob2 <- Problem(Minimize(obj2), list(fwd_constraint_exact, tots))
  result2 <- tryCatch(
    solve(prob2, solver = "SCS", eps = 1e-18, max_iters = 50000),
    error = function(e) {
      message("SCS failed, trying CLARABEL...")
      solve(prob2, solver = "CLARABEL")
    }
  )
  cat("Solver status:", result2$status, "\n")
  if (!result2$status %in% c("optimal", "optimal_inaccurate")) {
    cat("Projection failed\n"); return(NULL)
  }

  Theta_proj     <- pmax(result2$getValue(Theta), 0)
  yhat <- A_star %*% Theta_proj
  resid <- Y - yhat
  print(max(abs(resid)))

  l2_dist <- sqrt(sum((Theta_proj - Theta_naive)^2))
  kl_dist <- sum(Theta_naive * log((Theta_naive + 1e-10) / (Theta_proj + 1e-10)))

  list(
    Theta_proj = Theta_proj,
    fwd_resid  = resid,
    status     = result2$status,
    obj_val    = result2$value,
    l2_dist    = l2_dist,
    kl_dist    = kl_dist
  )
}

