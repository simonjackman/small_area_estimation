content = r"""library(volesti)
library(Matrix)
library(highs)
library(limSolve)
library(here)
library(tidyverse)

load(here("data/t_wentworth_mat_adjusted.RData"), verbose = TRUE)

set.seed(42)

J <- nrow(A_raw); K <- ncol(A_raw); P <- ncol(V_counts)
n_j <- rowSums(A_raw); n_k <- colSums(A_raw)

sample_pp_volesti <- function(j, A_raw, V_counts,
                               B           = 1000,
                               walk        = "CDHR",
                               walk_length = 10,
                               tol         = 1e-8) {

  P        <- ncol(V_counts)
  active_k <- which(A_raw[j,] > 0)
  n_active <- length(active_k)

  if (n_active == 0) return(NULL)

  a_j    <- A_raw[j, active_k]
  v_j    <- V_counts[j, ]
  n_j    <- sum(a_j)
  n_vars <- n_active * P

  x_p <- as.vector(outer(a_j, v_j / n_j))   # interior point in count scale

  # Equality constraints:
  #   sum_i x[i,p] = v_j[p]  for each p   (party totals)
  #   sum_p x[i,p] = a_j[i]  for each i   (SA1 row totals)
  A_eq <- rbind(
    kronecker(diag(P),         matrix(1, 1, n_active)),
    kronecker(matrix(1, 1, P), diag(n_active))
  )
  b_eq <- c(as.numeric(v_j), as.numeric(a_j))

  resid <- max(abs(A_eq %*% x_p - b_eq))
  if (resid > tol * n_j)
    warning(sprintf("PP %d: equality residual %.2e", j, resid))

  # Null space via QR -- more reliable than SVD for structured sparse matrices
  # Expected d_null = (n_active - 1) * (P - 1)
  N_null <- limSolve::Null(A_eq)
  d_null <- ncol(N_null)

  fixed_result <- function()
    matrix(rep(as.integer(round(x_p)), B), nrow = n_vars, ncol = B)

  if (d_null == 0)
    return(list(N = fixed_result(), active_k = active_k,
                r_cheby = 0, d_null = 0L))

  # Box constraints in z-space: 0 <= x_p + N_null %*% z <= ub
  ub  <- as.vector(outer(a_j, rep(1, P)))
  lb  <- rep(0, n_vars)
  A_z <- rbind(N_null, -N_null)
  b_z <- c(ub - x_p, x_p - lb)

  # Chebyshev centre for a good interior starting point
  norms_z   <- sqrt(rowSums(A_z^2))
  res_cheby <- highs_solve(
    L     = c(rep(0, d_null), -1),
    A     = cbind(A_z, norms_z),
    lhs   = rep(-Inf, nrow(A_z)),
    rhs   = b_z,
    lower = c(rep(-Inf, d_null), 0),
    upper = rep(Inf, d_null + 1)
  )

  r_cheby <- res_cheby$primal_solution[d_null + 1]

  if (is.null(r_cheby) || r_cheby < tol) {
    warning(sprintf("PP %d: Chebyshev radius near zero (%.2e)", j, r_cheby %||% 0))
    return(list(N = fixed_result(), active_k = active_k,
                r_cheby = r_cheby %||% 0, d_null = d_null))
  }

  P_z     <- Hpolytope(A = A_z, b = b_z)
  ib      <- inner_ball(P_z)
  z_start <- ib[1:d_null]

  samps_z <- tryCatch(
    sample_points(P_z, n = B,
                  random_walk  = list(walk = walk, walk_length = walk_length,
                                      starting_point = z_start),
                  distribution = list(density = "uniform")),
    error = function(e) {
      warning(sprintf("PP %d volesti error: %s", j, e$message))
      NULL
    }
  )

  if (is.null(samps_z))
    return(list(N = fixed_result(), active_k = active_k,
                r_cheby = r_cheby, d_null = d_null))

  # Map back to count space, clip to [0, ub], round: n_vars x B integer matrix
  N_mat <- apply(samps_z, 2, function(z)
    as.integer(round(pmax(pmin(x_p + N_null %*% z, ub), lb)))
  )

  list(N = N_mat, active_k = active_k, r_cheby = r_cheby, d_null = d_null)
}

# ---- Main sampler -------------------------------------------------------
sample_theta_k_volesti <- function(A_raw, V_counts,
                                    B           = 1000,
                                    walk        = "CDHR",
                                    walk_length = 10,
                                    n_cores     = parallel::detectCores() - 1) {
  J <- nrow(A_raw); K <- ncol(A_raw); P <- ncol(V_counts)
  n_k <- colSums(A_raw)

  cat(sprintf("Sampling via volesti: J=%d PPs, B=%d samples, %d cores\n",
              J, B, n_cores))

  # Socket cluster: workers explicitly load packages (mclapply fork doesn't
  # reliably inherit namespaces for volesti/highs)
  cl <- parallel::makeCluster(n_cores)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterExport(
    cl,
    varlist = c("sample_pp_volesti", "A_raw", "V_counts", "B", "walk", "walk_length"),
    envir   = environment()
  )
  parallel::clusterEvalQ(cl, {
    library(volesti); library(limSolve); library(highs)
  })

  pp_results <- parallel::parLapplyLB(
    cl, seq_len(J),
    function(j) tryCatch(
      sample_pp_volesti(j, A_raw, V_counts, B, walk, walk_length),
      error = function(e) list(error = conditionMessage(e))
    )
  )

  n_ok     <- sum(sapply(pp_results, function(r) !is.null(r) && is.null(r$error)))
  d_nulls  <- sapply(pp_results, function(r) if (!is.null(r$d_null))  r$d_null  else NA_integer_)
  r_chebys <- sapply(pp_results, function(r) if (!is.null(r$r_cheby)) r$r_cheby else NA_real_)
  errors   <- sapply(pp_results, function(r) r$error %||% "")
  if (any(nchar(errors) > 0)) {
    cat("Errors:\n")
    for (e in errors[nchar(errors) > 0]) cat(" ", e, "\n")
  }

  cat(sprintf("%d/%d PPs succeeded\n", n_ok, J))
  cat(sprintf("  d_null:  min=%.0f  mean=%.1f  max=%.0f  (expected (n_active-1)*(P-1))\n",
              min(d_nulls, na.rm = TRUE), mean(d_nulls, na.rm = TRUE), max(d_nulls, na.rm = TRUE)))
  cat(sprintf("  r_cheby: min=%.4f  mean=%.4f\n",
              min(r_chebys, na.rm = TRUE), mean(r_chebys, na.rm = TRUE)))

  # Aggregate: N_kp[b,k,p] = sum_j N_{jkp}(b)
  N_kp <- array(0L, c(B, K, P))

  for (j in seq_len(J)) {
    res_j <- pp_results[[j]]
    if (is.null(res_j) || !is.null(res_j$error)) next
    active_k <- res_j$active_k
    n_active <- length(active_k)
    # res_j$N is (n_active*P) x B; reshape to [n_active, P, B] then add
    N_arr <- array(res_j$N, dim = c(n_active, P, B))
    for (ii in seq_along(active_k))
      N_kp[, active_k[ii], ] <- N_kp[, active_k[ii], ] + t(N_arr[ii, , ])
  }

  theta_k <- sweep(N_kp, 2, n_k, "/")
  theta_k[is.nan(theta_k)] <- 0
  dimnames(theta_k) <- list(NULL, colnames(A_raw), colnames(V_counts))

  list(theta_k  = theta_k,
       N_kp     = N_kp,
       d_nulls  = d_nulls,
       r_chebys = r_chebys)
}

# ---- Test single PP interactively before parallel run -------------------
cat("Testing PP 1...\n")
z <- sample_pp_volesti(1, A_raw, V_counts, B = 10)
cat(sprintf("PP1: d_null=%d  r_cheby=%.4f  N dims=%s\n",
            z$d_null, z$r_cheby %||% NA, paste(dim(z$N), collapse = "x")))

foo <- sample_theta_k_volesti(A_raw, V_counts, B = 1000)

getCIs <- function(theta_k, A_raw) {
  n_k <- colSums(A_raw) |> as_tibble(rownames = "SA1") |> rename(n_k = value)
  m   <- apply(theta_k, c(2, 3), mean) |>
    as_tibble(rownames = "SA1") |>
    pivot_longer(-SA1, names_to = "party", values_to = "mean")
  cis <- apply(theta_k, c(2, 3), function(x) quantile(x, c(0.025, 0.975)))
  lo  <- cis[1,,] |> as_tibble(rownames = "SA1") |>
    pivot_longer(-SA1, names_to = "party", values_to = "lo")
  hi  <- cis[2,,] |> as_tibble(rownames = "SA1") |>
    pivot_longer(-SA1, names_to = "party", values_to = "hi")
  left_join(m, lo, by = c("SA1", "party")) |>
    left_join(hi, by = c("SA1", "party")) |>
    left_join(n_k, by = "SA1")
}

plotData <- getCIs(foo$theta_k, A_raw)

plotData |>
  filter(party == "Teal") |>
  arrange(desc(mean))
"""

path = "/Users/jackman/Documents/Projects/oz/small_area_estimation/analysis/sa1/volesti_production.R"
with open(path, "w") as f:
    f.write(content)
print("Written OK:", path)
print("Lines:", content.count("\n"))
