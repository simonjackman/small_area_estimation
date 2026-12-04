# quad program to push PRAE onto feasible set of forward equation

library(tidyverse)
library(here)

library(quadprog)
library(Matrix)


#' Project proportional allocation estimates onto the feasible set
#' 
#' Solves: min ||theta - theta_naive||^2
#'         s.t. A_tilde %*% theta = y_share
#'              0 <= theta <= 1
#'
#' @param A_tilde  J x K row-normalised allocation matrix
#' @param y_share  J-vector of polling place vote shares for party p
#' @param theta_naive  K-vector of naive proportional allocation estimates
#' @param tol  tolerance for constraint feasibility checks

library(osqp)
library(Matrix)

project_multinomial <- function(A, Y, Theta_naive) {
  # A:           J x K row-normalised allocation matrix
  # Y:           J x P observed polling place vote shares
  # Theta_naive: K x P naive SA1 vote share estimates
  
  J <- nrow(A); K <- ncol(A); P <- ncol(Y)
  KP <- K * P
  
  # Vectorise: theta = vec(Theta), stacking columns
  # so theta[(p-1)*K + k] = Theta[k,p]
  
  theta_naive_vec <- as.vector(Theta_naive)  # length KP
  
  # --- Objective: min ||theta - theta_naive||^2 ---
  Pmat <- 2 * Matrix::Diagonal(KP)
  qvec <- -2 * theta_naive_vec
  
  # --- Constraint 1: forward model A Theta = Y ---
  # vec(A Theta) = (I_P kron A) vec(Theta) = vec(Y)
  # (I_P kron A) is JP x KP
  fwd <- Matrix::kronecker(Matrix::Diagonal(P), A)  # JP x KP
  
  # --- Constraint 2: simplex for each SA1 ---
  # sum_p Theta[k,p] = 1 for each k
  # = (1_P' kron I_K) vec(Theta) = 1_K
  # (1_P' kron I_K) is K x KP
  simplex <- Matrix::kronecker(Matrix::Matrix(rep(1,P), 1, P),
                               Matrix::Diagonal(K))  # K x KP
  
  # Stack equality constraints: (JP + K) x KP
  A_eq <- rbind(fwd, simplex)
  l_eq <- c(as.vector(Y), rep(1, K))
  u_eq <- l_eq  # equalities: l = u
  
  # --- Constraint 3: non-negativity 0 <= theta <= 1 ---
  # combined with equalities via rbind
  A_con <- rbind(A_eq, Matrix::Diagonal(KP))
  l_con <- c(l_eq, rep(0, KP))
  u_con <- c(u_eq, rep(1, KP))
  
  # --- Solve ---
  prob <- osqp::osqp(
    P = Pmat,
    q = qvec,
    A = A_con,
    l = l_con,
    u = u_con,
    pars = osqp::osqpSettings(
      verbose     = FALSE,
      eps_abs     = 1e-8,
      eps_rel     = 1e-8,
      max_iter    = 10000,
      polishing   = TRUE
    )
  )
  
  result <- prob@Solve()
  Theta_proj <- matrix(result$x, nrow = K, ncol = P)
  
  # Diagnostics
  fwd_resid_naive <- Y - A %*% Theta_naive
  fwd_resid_proj  <- Y - A %*% Theta_proj
  
  simplex_resid_naive <- rowSums(Theta_naive) - 1
  simplex_resid_proj  <- rowSums(Theta_proj) - 1
  
  list(
    Theta_naive          = Theta_naive,
    Theta_proj           = Theta_proj,
    correction           = Theta_proj - Theta_naive,
    fwd_resid_naive      = fwd_resid_naive,
    fwd_resid_proj       = fwd_resid_proj,
    simplex_resid_naive  = simplex_resid_naive,
    simplex_resid_proj   = simplex_resid_proj,
    norm_correction      = norm(Theta_proj - Theta_naive, "F"),
    norm_fwd_naive       = norm(fwd_resid_naive, "F"),
    norm_fwd_proj        = norm(fwd_resid_proj, "F"),
    max_simplex_viol     = max(abs(simplex_resid_proj)),
    satisfies_nonneg     = all(Theta_proj >= -1e-6),
    status               = result$info$status
  )
}

# --- Example usage ---
set.seed(42)
J <- 8; K <- 40; P <- 4  # 4 parties

# Raw allocation matrix
A_raw <- matrix(0, J, K)
for (k in 1:K) {
  places <- sample(1:J, sample(1:3, 1, prob = c(0.4,0.4,0.2)))
  A_raw[places, k] <- runif(length(places), 10, 200)
}

n_j <- rowSums(A_raw); n_k <- colSums(A_raw)
A   <- sweep(A_raw, 1, n_j, "/")          # row-normalised J x K
B   <- t(sweep(A_raw, 2, n_k, "/"))       # K x J

# Simulate true SA1 vote shares on simplex
Theta_true <- t(apply(matrix(rexp(K*P), K, P), 1, function(x) x/sum(x)))

# Observed polling place shares
Y_raw  <- A %*% Theta_true + matrix(rnorm(J*P, 0, 0.005), J, P)
Y      <- t(apply(Y_raw, 1, function(x) pmax(x,0)/sum(pmax(x,0))))

# Naive estimator
Theta_naive <- B %*% Y

# Check naive simplex constraint
cat("Naive row sums (should be 1):", 
    round(range(rowSums(Theta_naive)), 6), "\n")

# Project
result <- project_multinomial(A, Y, Theta_naive)

cat("Status:", result$status, "\n")
cat("Forward model residual norm - naive:    ", 
    round(result$norm_fwd_naive, 6), "\n")
cat("Forward model residual norm - projected:", 
    round(result$norm_fwd_proj,  6), "\n")
cat("Max simplex violation - projected:", 
    round(result$max_simplex_viol, 8), "\n")
cat("Correction Frobenius norm:", 
    round(result$norm_correction, 6), "\n")
cat("RMSE vs truth - naive:    ", 
    round(sqrt(mean((result$Theta_naive - Theta_true)^2)), 4), "\n")
cat("RMSE vs truth - projected:", 
    round(sqrt(mean((result$Theta_proj  - Theta_true)^2)), 4), "\n")


## real data example
load(here("data/t_wentworth_mat.RData"))
J <- dim(A)[1]; K <- dim(A)[2]

y <- y |> 
  select(starts_with("per_")) |> 
  as.matrix()

y <- t(apply(y,1,function(x)x/sum(x)))
P <- dim(y)[2]

Theta_naive <- B %*% y
dimnames(Theta_naive) <- NULL
dimnames(A) <- NULL
result <- project_multinomial(A, y, Theta_naive)

project_multinomial_soft <- function(A, Y, Theta_naive, lambda = 100) {
  J <- nrow(A); K <- ncol(A); P <- ncol(Y)
  KP <- K * P

  theta_naive_vec <- as.vector(Theta_naive)

  # Objective: ||theta - theta_naive||^2 + lambda * ||fwd_constraint||^2
  # = theta' (I + lambda * A'A kron I_P) theta - 2*(theta_naive + lambda*(I_P kron A')vec(Y))' theta
  fwd_block <- Matrix::kronecker(Matrix::Diagonal(P), A)  # JP x KP
  Pmat <- 2 * (Matrix::Diagonal(KP) + lambda * Matrix::t(fwd_block) %*% fwd_block)
  qvec <- -2 * (theta_naive_vec + lambda * as.vector(Matrix::t(fwd_block) %*% as.vector(Y)))

  # Simplex constraint only (no forward equality)
  simplex <- Matrix::kronecker(Matrix::Matrix(rep(1, P), 1, P), Matrix::Diagonal(K))
  l_eq <- rep(1, K); u_eq <- l_eq

  A_con <- rbind(simplex, Matrix::Diagonal(KP))
  l_con <- c(l_eq, rep(0, KP))
  u_con <- c(u_eq, rep(1, KP))

  prob <- osqp::osqp(P = Pmat, q = qvec, A = A_con, l = l_con, u = u_con,
    pars = osqp::osqpSettings(verbose = FALSE, eps_abs = 1e-8, eps_rel = 1e-8,
                               max_iter = 20000, polishing = TRUE))
  raw <- prob@Solve()
  Theta_proj <- matrix(raw$x, nrow = K, ncol = P)

  list(
    Theta_proj          = Theta_proj,
    Theta_naive         = Theta_naive,
    status              = raw$info$status,
    fwd_resid_proj      = Y - A %*% Theta_proj,
    fwd_resid_naive     = Y - A %*% Theta_naive,
    simplex_resid_proj  = rowSums(Theta_proj) - 1,
    simplex_resid_naive = rowSums(Theta_naive) - 1
  )
}

result <- project_multinomial_soft(A, y, Theta_naive)

## work with counts -----------------------------------------------------
project_multinomial_weighted <- function(A_raw, V_counts, lambda = 1.0) {
  # A_raw:    J x K raw allocation counts
  # V_counts: J x P raw vote counts at polling places
  
  n_j <- rowSums(A_raw)      # polling place turnout
  n_k <- colSums(A_raw)      # SA1 turnout
  A   <- sweep(A_raw, 1, n_j, "/")   # row-normalised, J x K
  Y   <- sweep(V_counts, 1, rowSums(V_counts), "/")  # shares, J x P
  
  # sanity check
  stopifnot(all(abs(rowSums(V_counts) - n_j) < 1))
  
  J <- nrow(A); K <- ncol(A); P <- ncol(V_counts)
  KP <- K * P
  
  # Naive estimate
  B           <- t(sweep(A_raw, 2, n_k, "/"))
  Theta_naive <- B %*% Y
  theta_naive_vec <- as.vector(Theta_naive)
  
  # Weighted forward operator: D_n^{1/2} A
  A_wtd <- sweep(A, 1, sqrt(n_j), "*")   # J x K
  fwd   <- Matrix::kronecker(Matrix::Diagonal(P), 
                              Matrix::Matrix(A_wtd))  # JP x KP
  
  # Weighted target: D_n^{1/2} Y (in vote shares)
  # or equivalently use raw counts / sqrt(n_j)
  Y_wtd_vec <- as.vector(sweep(Y, 1, sqrt(n_j), "*"))
  
  # SA1 correction weight: D_k
  W_k  <- Matrix::kronecker(Matrix::Diagonal(P),
                             Matrix::Diagonal(x=n_k))   # KP x KP
  
  # Objective: theta'(W_k + lambda fwd'fwd)theta 
  #            - 2(W_k theta_naive + lambda fwd' Y_wtd)' theta
  Pmat <- 2 * (W_k + lambda * Matrix::t(fwd) %*% fwd)
  qvec <- -2 * as.vector(W_k %*% theta_naive_vec + 
                          lambda * Matrix::t(fwd) %*% Y_wtd_vec)
  
  # Constraints: simplex + non-negativity
  simplex <- Matrix::kronecker(
    Matrix::Matrix(rep(1,P), 1, P),
    Matrix::Diagonal(K))
  
  A_con <- rbind(simplex, Matrix::Diagonal(KP))
  l_con <- c(rep(1, K), rep(0, KP))
  u_con <- c(rep(1, K), rep(1, KP))
  
  prob <- osqp::osqp(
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
      polishing  = TRUE
    )
  )
  
  result     <- prob@Solve()
  Theta_proj <- matrix(result$x, nrow = K, ncol = P)
  
  # Diagnostics in count space
  V_fitted_naive <- sweep(A %*% Theta_naive, 1, n_j, "*")
  V_fitted_proj  <- sweep(A %*% Theta_proj,  1, n_j, "*")
  
  list(
    Theta_proj         = Theta_proj,
    correction         = Theta_proj - Theta_naive,
    # Residuals in count space
    count_resid_naive  = V_counts - V_fitted_naive,
    count_resid_proj   = V_counts - V_fitted_proj,
    norm_count_naive   = norm(V_counts - V_fitted_naive, "F"),
    norm_count_proj    = norm(V_counts - V_fitted_proj,  "F"),
    max_simplex_viol   = max(abs(rowSums(Theta_proj) - 1)),
    satisfies_nonneg   = all(Theta_proj >= -1e-6),
    status             = result$info$status,
    lambda             = lambda
  )
}

load(here("data/t_wentworth_mat.RData"))

A_raw <- sa1_wentworth |> 
  select(SA1,pp_nm,votes) |> 
  pivot_wider(names_from = SA1, values_from = votes, values_fill = 0) |>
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

feasibility_int <- sapply(1:ncol(Y), function(p) {
  y_p <- Y[, p]
  res <- lpSolve::lp(
    direction    = "min",
    objective.in = rep(0, ncol(A_int)),
    const.mat    = A_int,
    const.dir    = rep("=", nrow(A_int)),
    const.rhs    = y_p
  )
  c(status = res$status, feasible = res$status == 0)
})
rownames(feasibility_int) <- c("status", "feasible")
colnames(feasibility_int) <- colnames(Y)
feasibility_int


y <- y |> 
  select(starts_with("per_")) |> 
  as.matrix()

y <- t(apply(y,1,function(x)x/sum(x)))

result_weighted <- project_multinomial_weighted(A_raw, V_counts, lambda = 1)

# hard constraint weighted/raw counts version -----------------------------------
project_multinomial_weighted_hard <- function(A_raw, V_counts, lambda_fallback = 1.0) {
  n_j <- rowSums(A_raw)
  n_k <- colSums(A_raw)
  A   <- sweep(A_raw, 1, n_j, "/")
  Y   <- sweep(V_counts, 1, rowSums(V_counts), "/")
  
  stopifnot(all(abs(rowSums(V_counts) - n_j) < 1))
  
  J <- nrow(A); K <- ncol(A); P <- ncol(V_counts)
  KP <- K * P
  
  B           <- t(sweep(A_raw, 2, n_k, "/"))
  Theta_naive <- B %*% Y
  theta_naive_vec <- as.vector(Theta_naive)
  
  # Objective: W_k-weighted distance to Theta_naive
  W_k  <- Matrix::kronecker(Matrix::Diagonal(P), Matrix::Diagonal(x = n_k))
  Pmat <- 2 * W_k
  qvec <- -2 * as.vector(W_k %*% theta_naive_vec)
  
  # Constraint 1: forward equality (I_P kron A) theta = vec(Y)
  fwd <- Matrix::kronecker(Matrix::Diagonal(P), Matrix::Matrix(A))
  
  # Constraint 2: simplex
  simplex <- Matrix::kronecker(Matrix::Matrix(rep(1, P), 1, P), Matrix::Diagonal(K))
  
  # Stack: equalities first, then non-negativity box
  A_eq  <- rbind(fwd, simplex)
  l_eq  <- c(as.vector(Y), rep(1, K))
  u_eq  <- l_eq
  
  A_con <- rbind(A_eq, Matrix::Diagonal(KP))
  l_con <- c(l_eq, rep(0, KP))
  u_con <- c(u_eq, rep(1, KP))
  
  prob <- osqp::osqp(
    P    = Pmat,
    q    = qvec,
    A    = A_con,
    l    = l_con,
    u    = u_con,
    pars = osqp::osqpSettings(
      verbose    = FALSE,
      eps_abs    = 1e-6,
      eps_rel    = 1e-6,
      max_iter   = 20000,
      polishing  = TRUE
    )
  )
  
  raw        <- prob@Solve()
  Theta_proj <- matrix(raw$x, nrow = K, ncol = P)
  
  # Detect solver failure (infeasible: result$x filled with OSQP sentinel)
  infeasible <- raw$info$status != "solved" || any(!is.finite(Theta_proj)) ||
                max(abs(Theta_proj), na.rm = TRUE) > 1e6
  
  if (infeasible) {
    warning(sprintf(
      "Hard constraint infeasible (status: '%s'). Falling back to soft penalty with lambda = %g.",
      raw$info$status, lambda_fallback
    ))
    return(project_multinomial_weighted(A_raw, V_counts, lambda = lambda_fallback))
  }
  
  V_fitted_naive <- sweep(A %*% Theta_naive, 1, n_j, "*")
  V_fitted_proj  <- sweep(A %*% Theta_proj,  1, n_j, "*")
  
  list(
    Theta_proj        = Theta_proj,
    Theta_naive       = Theta_naive,
    correction        = Theta_proj - Theta_naive,
    count_resid_naive = V_counts - V_fitted_naive,
    count_resid_proj  = V_counts - V_fitted_proj,
    norm_count_naive  = norm(V_counts - V_fitted_naive, "F"),
    norm_count_proj   = norm(V_counts - V_fitted_proj,  "F"),
    max_simplex_viol  = max(abs(rowSums(Theta_proj) - 1)),
    satisfies_nonneg  = all(Theta_proj >= -1e-6),
    status            = raw$info$status,
    used_fallback     = FALSE
  )
}

result_weighted <- project_multinomial_weighted_hard(A_raw, V_counts)

