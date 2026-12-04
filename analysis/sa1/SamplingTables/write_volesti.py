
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

# Sample integer counts N_{jkp} for one polling place j.
#
# Constraints:
#   sum_p N_{jkp} = A_raw[j,k]    for each active k   (row totals)
#   sum_k N_{jkp} = V_counts[j,p] for each p           (party totals)
#   0 <= N_{jkp} <= A_raw[j,k]
#
# We work in the null space of the equality constraints and sample the
# continuous relaxation via volesti, then round to integers.
# Interior point x_p: proportional allocation in count scale.

sample_pp_volesti <- function(j, A_raw, V_counts,
                               B           = 1000,
                               walk        = "CDHR",
                               walk_length = 10,
                               tol         = 1e-8) {

  P        <- ncol(V_counts)
  active_k <- which(A_raw[j,] > 0)
  n_active <- length(active_k)

  if (n_active == 0) return(NULL)

  a_j <- A_raw[j, active_k]     # row totals at active SA1s
  v_j <- V_counts[j, ]          # party totals at this PP
  n_j <- sum(a_j)

  # Variables x[i + n_active*(p-1)] = N_{j, active_k[i], p}
  n_vars <- n_active * P

  # Interior point: proportional allocation in count scale
  x_p <- as.vector(outer(a_j, v_j / n_j))

  # Equality constraints:
  #   sum_i x[i,p] = v_j[p]   for each p  (party totals)
  #   sum_p x[i,p] = a_j[i]   for each i  (SA1 totals)
  A_eq <- rbind(
    kronecker(diag(P),       matrix(1, 1, n_active)),
    kronecker(matrix(1,1,P), diag(n_active))
  )
  b_eq <- c(as.numeric(v_j), as.numeric(a_j))

  resid <- max(abs(A_eq %*% x_p - b_eq))
  if (resid > tol * n_j)
    warning(sprintf("PP %d: equality residual %.2e (tol=%.2e)", j, resid, tol * n_j))

  svd_A  <- svd(A_eq)
  tol_sv <- max(dim(A_eq)) * max(svd_A$d) * .Machine$double.eps
  null_i <- which(svd_A$d < tol_sv)

  diag_info <- list(
    j        = j,
    n_active = n_active,
    xp_range = range(x_p),
    rank     = sum(svd_A$d >= tol_sv),
    d_null   = length(null_i)
  )

  fixed_result <- function()
    matrix(rep(as.integer(round(x_p)), B), nrow = n_vars, ncol = B)

  if (length(null_i) == 0)
    return(list(N = fixed_result(), active_k = active_k,
                r_cheby = 0, d_null = 0, diag = diag_info))

  N_null <- svd_A$v[, null_i, drop = FALSE]
  d_null <- ncol(N_null)

  # Box constraints in z-space: 0 <= x_p + N_null z <= a_j[i] for all i,p
  ub <- as.vector(outer(a_j, rep(1, P)))
  lb <- rep(0, n_vars)
  A_z <- rbind(N_null, -N_null)
  b_z <- c(ub - x_p, x_p - lb)
  diag_info$min_bz <- min(b_z)

  norms_z   <- sqrt(rowSums(A_z^2))
  res_cheby <- highs_solve(
    L     = c(rep(0, d_null), -1),
    A     = cbind(A_z, norms_z),
    lhs   = rep(-Inf, nrow(A_z)),
    rhs   = b_z,
    lower = c(rep(-Inf, d_null), 0),
    upper = rep(Inf, d_null + 1)
  )

  z0      <- res_cheby$primal_solution[1:d_null]
  r_cheby <- res_cheby$primal_solution[d_null + 1]
  diag_info$r_cheby <- r_cheby

  if (r_cheby < tol) {
    warning(sprintf("PP %d: Chebyshev radius near zero (%.2e)", j, r_cheby))
    return(list(N = fixed_result(), active_k = active_k,
                r_cheby = r_cheby, d_null = d_null, diag = diag_info))
  }

  P_z     <- Hpolytope(A = A_z, b = b_z)
  ib      <- inner_ball(P_z)
  z_start <- ib[1:d_null]
  diag_info$r_inner <- ib[d_null + 1]

  samps_z <- tryCatch(
    sample_points(P_z, n = B,
                  random_walk  = list(walk = walk, walk_length = walk_length,
                                      starting_point = z_start),
                  distribution = list(density = "uniform")),
    error = function(e) { warning(sprintf("PP %d volesti error: %s", j, e$message)); NULL }
  )

  if (is.null(samps_z))
    return(list(N = fixed_result(), active_k = active_k,
                r_cheby = r_cheby, d_null = d_null, diag = diag_info))

  # Map to count space, clip to [lb, ub], round to integers: n_vars x B
  N_mat <- apply(samps_z, 2, function(z)
    as.integer(round(pmax(pmin(x_p + N_null %*% z, ub), lb)))
  )

  list(N = N_mat, active_k = active_k,
       r_cheby = r_cheby, d_null = d_null, diag = diag_info)
}

# ---- Main: sample across all polling places and aggregate ----------------
#
# Returns:
#   N_kp[b,k,p]    integer counts  (B x K x P)
#   theta_k[b,k,p] vote shares     (B x K x P)

sample_theta_k_volesti <- function(A_raw, V_counts,
                                    B           = 1000,
                                    walk        = "CDHR",
                                    walk_length = 10,
                                    n_cores     = parallel::detectCores() - 1) {
  J <- nrow(A_raw); K <- ncol(A_raw); P <- ncol(V_counts)
  n_k <- colSums(A_raw)

  cat(sprintf("Sampling via volesti: J=%d PPs, B=%d samples\n", J, B))

  pp_results <- parallel::mclapply(
    seq_len(J),
    function(j) tryCatch(
      sample_pp_volesti(j, A_raw, V_counts, B, walk, walk_length),
      error = function(e) structure(list(message = conditionMessage(e)), class = "pp_error")
    ),
    mc.cores       = n_cores,
    mc.preschedule = FALSE,
    mc.silent      = TRUE
  )

  diags <- lapply(pp_results, function(r)
    if (!inherits(r, "pp_error") && !is.null(r)) r$diag else NULL)
  cat(sprintf("\n%d/%d PPs returned results\n", sum(!sapply(pp_results, is.null)), J))
  for (dg in diags[!sapply(diags, is.null)]) {
    cat(sprintf("  PP %2d: n_active=%d, d_null=%d, r_cheby=%.4f, r_inner=%.4f, min_bz=%.4f\n",
                dg$j, dg$n_active, dg$d_null,
                dg$r_cheby %||% NA, dg$r_inner %||% NA, dg$min_bz %||% NA))
  }

  d_nulls  <- sapply(pp_results, function(r) if (!is.null(r)) r$d_null  else NA)
  r_chebys <- sapply(pp_results, function(r) if (!is.null(r)) r$r_cheby else NA)
  cat(sprintf("\n  d_null: min=%d, mean=%.1f, max=%d\n",
              min(d_nulls, na.rm=TRUE), mean(d_nulls, na.rm=TRUE), max(d_nulls, na.rm=TRUE)))
  cat(sprintf("  Chebyshev radius: min=%.4f, mean=%.4f\n",
              min(r_chebys, na.rm=TRUE), mean(r_chebys, na.rm=TRUE)))

  # Aggregate to SA1 level: N_kp[b,k,p] = sum_j N_{jkp}(b)
  N_kp <- array(0L, c(B, K, P))

  for (j in seq_len(J)) {
    res_j <- pp_results[[j]]
    if (is.null(res_j) || inherits(res_j, "pp_error")) next

    active_k <- res_j$active_k
    n_active <- length(active_k)
    # res_j$N is (n_active*P) x B: N[i + n_active*(p-1), b] = N_{j,k_i,p}(b)
    for (b in seq_len(B)) {
      N_b <- matrix(res_j$N[, b], nrow = n_active, ncol = P)  # n_active x P
      for (ii in seq_along(active_k))
        N_kp[b, active_k[ii], ] <- N_kp[b, active_k[ii], ] + N_b[ii, ]
    }
  }

  theta_k <- sweep(N_kp, 2, n_k, "/")
  theta_k[is.nan(theta_k)] <- 0
  dimnames(theta_k) <- list(NULL, colnames(A_raw), colnames(V_counts))

  list(
    theta_k    = theta_k,
    N_kp       = N_kp,
    pp_results = pp_results,
    d_nulls    = d_nulls,
    r_chebys   = r_chebys
  )
}

foo <- sample_theta_k_volesti(A_raw, V_counts, B = 1000)
"""

out = "/Users/jackman/Documents/Projects/oz/small_area_estimation/analysis/sa1/volesti_production.R"
with open(out, "w") as f:
    f.write(content)
print("Written:", out)
