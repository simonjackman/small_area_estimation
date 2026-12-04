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
V_totals <- colSums(A_tilde)

library(CVXR)
library(Matrix)

maximize_dispersion_l1 <- function(A_star, V_counts, tol = 1e-8) {
  J <- nrow(A_star); K <- ncol(A_star); P <- ncol(V_counts)
  KP <- K * P
  n_j <- rowSums(V_counts)
  Y   <- sweep(V_counts, 1, n_j, "/")
  n_k <- rowSums(A_star)
  
  # Division-wide vote shares (fixed on S)
  theta_bar <- colSums(V_counts) / sum(V_counts)  # P-vector
  
  # Variables: [vec(Theta) (KP), t (KP)]
  # t_kp >= |theta_kp - theta_bar_p|
  # Maximise sum(t)
  
  n_vars <- 2 * KP
  
  # Objective: maximise sum(t) = minimise -sum(t)
  obj <- c(rep(0, KP), rep(-1, KP))
  
  # Forward model
  fwd <- Matrix::kronecker(
    Matrix::Diagonal(P),
    Matrix::Matrix(A_star, sparse=TRUE))
  
  # Simplex
  simplex <- Matrix::kronecker(
    Matrix::Matrix(t(rep(1,P)), sparse=TRUE),
    Matrix::Diagonal(K))
  
  # |theta_kp - theta_bar_p| <= t_kp:
  # theta_kp - theta_bar_p <= t_kp  =>  theta_kp - t_kp <= theta_bar_p
  # -(theta_kp - theta_bar_p) <= t_kp => -theta_kp - t_kp <= -theta_bar_p
  
  theta_bar_vec <- rep(theta_bar, each=K)  # KP-vector
  
  # Stack constraint matrix
  fwd_full     <- cbind(fwd,
    Matrix::Matrix(0, nrow(fwd), KP, sparse=TRUE))
  simplex_full <- cbind(simplex,
    Matrix::Matrix(0, K, KP, sparse=TRUE))
  
  # t >= theta - theta_bar: -theta + t >= -theta_bar
  abs1 <- cbind(-Matrix::Diagonal(KP),  Matrix::Diagonal(KP))
  # t >= -(theta - theta_bar): theta + t >= theta_bar
  abs2 <- cbind( Matrix::Diagonal(KP),  Matrix::Diagonal(KP))
  
  A_con <- rbind(fwd_full, simplex_full, abs1, abs2)
  lhs   <- c(as.vector(Y), rep(1,K),
              -theta_bar_vec, theta_bar_vec)
  rhs   <- c(as.vector(Y), rep(1,K),
              rep(Inf, KP), rep(Inf, KP))
  
  lower <- c(rep(0, KP), rep(0, KP))   # theta >= 0, t >= 0
  upper <- c(rep(1, KP), rep(1, KP))   # theta <= 1, t <= 1
  
  res <- highs_solve(
    L     = obj,
    A     = A_con,
    lhs   = lhs,
    rhs   = rhs,
    lower = lower,
    upper = upper
  )
  
  cat("Status:", res$info$primal_solution_status, "\n")
  
  Theta <- matrix(res$primal_solution[1:KP], K, P)
  
  # Diagnostics
  var_by_party <- apply(Theta, 2, var)
  cat("Variance by party:\n")
  print(round(var_by_party, 6))
  cat("Total L1 dispersion:", 
      round(-res$info$objective_function_value, 4), "\n")
  
  list(Theta = Theta, status = res$info$primal_solution_status,
       dispersion = -res$info$objective_function_value,
       var_by_party = var_by_party)
}

res_md <- maximize_dispersion_l1(A_star, V_counts)
save(res_md, file = here("data/wentworth_res_md.RData"))
resid <- Y - A_star %*% res_md$Theta
