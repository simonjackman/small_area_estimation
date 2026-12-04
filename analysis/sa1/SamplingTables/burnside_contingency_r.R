# burnside_contingency.R
#
# R translation of Diaconis & Howes (2025) lumped Burnside process
# for uniform sampling of contingency tables with fixed marginals.
#
# Source: contingency_tables.jl + cycles.jl
#         https://github.com/Michael-Howes/BurnsideProcess/
#
# Reference:
#   Diaconis, P. & Howes, M. (2025). Random sampling of contingency
#   tables and partitions: Two practical examples of the Burnside
#   process. Statistics and Computing 35: 181.
#
# The lumped Burnside step:
#   Stage 1 (sample_row_and_col_sums):
#     For each cell T[i,j] > 0, draw cycle type of uniform random
#     permutation of S_{T[i,j]} via discrete stick-breaking.
#     Accumulate per-cycle-length row and column sums.
#   Stage 2 (sample_table):
#     For each active cycle length l, independently sample a subtable
#     from the Fisher-Yates (multivariate hypergeometric) distribution
#     with the accumulated row/column sums, multiply by l, and sum.
#
# The Fisher-Yates sampling uses the EXACT conditional hypergeometric
# distribution at each cell -- no importance weights needed.
# The chain has the uniform distribution over tables as its stationary
# distribution.

library(here)
library(tidyverse)

# -------------------------------------------------------
# random_cycles
#
# Sample cycle lengths of a uniform random permutation of S_n
# using discrete stick-breaking (Diaconis & Howes cycles.jl).
#
# Algorithm: draw uniform integer from {1,...,k}, that is the next
# cycle length; subtract and repeat until k = 0.
#
# This is equivalent to (but faster than) generating a uniform
# random permutation and finding its cycle type.
# -------------------------------------------------------
random_cycles <- function(n) {
  if (n <= 0L) return(integer(0))
  cycles <- integer(0)
  k      <- as.integer(n)
  while (k > 0L) {
    l      <- sample.int(k, 1L)
    cycles <- c(cycles, l)
    k      <- k - l
  }
  cycles
}

# -------------------------------------------------------
# sample_fisher_yates
#
# Sample a contingency table with given row sums r and column sums c
# from the Fisher-Yates (multivariate hypergeometric) distribution.
#
# Fills cells (i,j) for i = 1..I-1, j = 1..J-1 sequentially,
# drawing from Hypergeometric(m=c[j], n=sum(c[(j+1):J]), k=r[i]).
# Last column and last row are determined exactly by the marginals.
#
# This uses the EXACT conditional distribution at each step,
# so no importance weights are needed and every sample is valid.
# -------------------------------------------------------
sample_fisher_yates <- function(r, c) {
  I <- length(r); J <- length(c)
  n <- sum(r)
  if (n == 0L) return(matrix(0L, I, J))
  stopifnot(n == sum(c))

  r <- as.integer(r)
  c <- as.integer(c)
  T <- matrix(0L, I, J)

  for (i in seq_len(I - 1L)) {
    for (j in seq_len(J - 1L)) {
      # Exact conditional: hypergeometric with
      #   m = c[j]              (successes in urn)
      #   n = sum(c[(j+1):J])  (failures in urn)
      #   k = r[i]             (draws)
      n_fail <- sum(c[(j + 1L):J])
      T[i,j] <- rhyper(1L, m = c[j], n = n_fail, k = r[i])
      r[i]   <- r[i] - T[i,j]
      c[j]   <- c[j] - T[i,j]
    }
    # Last column: determined by row residual
    T[i, J] <- r[i]
    c[J]    <- c[J] - r[i]
    r[i]    <- 0L
  }
  # Last row: determined by column residuals
  T[I, ] <- c
  T
}

# -------------------------------------------------------
# sample_row_and_col_sums
#
# Stage 1 of the lumped Burnside step.
# For each non-zero cell T[i,j], decompose T[i,j] into cycle lengths
# via stick-breaking, and accumulate per-cycle-length row/column sums.
#
# Returns a list with:
#   r_by_l: named list, r_by_l[[l]] = I-vector of row sums for cycle length l
#   c_by_l: named list, c_by_l[[l]] = J-vector of col sums for cycle length l
#   active: integer vector of cycle lengths that appeared
# -------------------------------------------------------
sample_row_and_col_sums <- function(T) {
  I <- nrow(T); J <- ncol(T)
  r_by_l <- list()
  c_by_l <- list()
  active  <- integer(0)

  for (i in seq_len(I)) {
    for (j in seq_len(J)) {
      if (T[i,j] > 0L) {
        cycles <- random_cycles(T[i,j])
        for (l in cycles) {
          key <- as.character(l)
          if (!is.null(r_by_l[[key]])) {
            r_by_l[[key]][i] <- r_by_l[[key]][i] + 1L
            c_by_l[[key]][j] <- c_by_l[[key]][j] + 1L
          } else {
            rv <- integer(I); rv[i] <- 1L
            cv <- integer(J); cv[j] <- 1L
            r_by_l[[key]] <- rv
            c_by_l[[key]] <- cv
            active  <- c(active, l)
          }
        }
      }
    }
  }
  list(r = r_by_l, c = c_by_l, active = active)
}

# -------------------------------------------------------
# sample_table
#
# Stage 2 of the lumped Burnside step.
# For each active cycle length l, sample a Fisher-Yates subtable
# with the accumulated row/column sums, multiply by l, and sum.
# -------------------------------------------------------
sample_table <- function(r_by_l, c_by_l, active, I, J) {
  T <- matrix(0L, I, J)
  for (l in active) {
    key <- as.character(l)
    X   <- sample_fisher_yates(r_by_l[[key]], c_by_l[[key]])
    T   <- T + l * X
  }
  T
}

# -------------------------------------------------------
# lumped_burnside_step
#
# One step of the lumped Burnside chain.
# -------------------------------------------------------
lumped_burnside_step <- function(T0) {
  I   <- nrow(T0); J <- ncol(T0)
  res <- sample_row_and_col_sums(T0)
  sample_table(res$r, res$c, res$active, I, J)
}

# -------------------------------------------------------
# lumped_burnside
#
# Run the lumped Burnside chain for `reps` steps from T0.
# Returns a reps x I x J array of sampled tables.
#
# Arguments:
#   T0     : I x J integer matrix (starting table, must have fixed marginals)
#   reps   : total number of steps
#   thin   : store every `thin`-th step after burnin
#   burnin : number of initial steps to discard
#   verbose: print progress every 1000 steps
# -------------------------------------------------------
lumped_burnside <- function(T0,
                             reps    = 10000L,
                             thin    = 1L,
                             burnin  = 0L,
                             verbose = TRUE) {
  I       <- nrow(T0); J <- ncol(T0)
  n_store <- floor((reps - burnin) / thin)
  Tables  <- array(0L, dim = c(n_store, I, J))
  T_curr  <- T0
  store_i <- 1L

  for (step in seq_len(reps)) {
    T_curr <- lumped_burnside_step(T_curr)

    if (step > burnin && ((step - burnin) %% thin == 0L)) {
      if (store_i <= n_store) {
        Tables[store_i,,] <- T_curr
        store_i           <- store_i + 1L
      }
    }

    if (verbose && step %% 1000L == 0L)
      cat(sprintf("Step %d / %d\n", step, reps))
  }
  Tables
}

# -------------------------------------------------------
# lumped_burnside_feature
#
# Run the chain and compute a scalar feature at each stored step.
# More memory-efficient than storing all tables when only a
# summary statistic is needed.
#
# Arguments:
#   fun    : function T -> scalar, applied to each sampled table
#   T0     : starting table
#   reps, thin, burnin, verbose: as above
# -------------------------------------------------------
lumped_burnside_feature <- function(fun,
                                     T0,
                                     reps    = 10000L,
                                     thin    = 1L,
                                     burnin  = 0L,
                                     verbose = TRUE) {
  n_store  <- floor((reps - burnin) / thin)
  features <- numeric(n_store)
  T_curr   <- T0
  store_i  <- 1L

  for (step in seq_len(reps)) {
    T_curr <- lumped_burnside_step(T_curr)

    if (step > burnin && ((step - burnin) %% thin == 0L)) {
      if (store_i <= n_store) {
        features[store_i] <- fun(T_curr)
        store_i           <- store_i + 1L
      }
    }

    if (verbose && step %% 1000L == 0L)
      cat(sprintf("Step %d / %d\n", step, reps))
  }
  features
}

# -------------------------------------------------------
# chi_sq_stat
#
# Pearson chi-squared statistic for independence in a
# contingency table (under the independence model).
# -------------------------------------------------------
chi_sq_stat <- function(T) {
  r <- rowSums(T); c <- colSums(T); n <- sum(r)
  E <- outer(r, c) / n
  sum((T - E)^2 / E)
}

# -------------------------------------------------------
# Mixing diagnostic: autocorrelation of chi-squared statistic
# -------------------------------------------------------
mixing_diagnostic <- function(T0, reps = 5000L,
                               thin = 1L, burnin = 500L) {
  features <- lumped_burnside_feature(
    chi_sq_stat, T0,
    reps = reps, thin = thin, burnin = burnin,
    verbose = FALSE
  )

  # Autocorrelation at lags 1, 5, 10, 50
  ac  <- acf(features, lag.max = 50, plot = FALSE)$acf[,,1]
  ess <- coda::effectiveSize(coda::as.mcmc(features))

  cat("Mixing diagnostics (chi-squared statistic):\n")
  cat(sprintf("  Lag-1 ACF:   %.3f\n", ac[2]))
  cat(sprintf("  Lag-5 ACF:   %.3f\n", ac[6]))
  cat(sprintf("  Lag-10 ACF:  %.3f\n", ac[11]))
  cat(sprintf("  Lag-50 ACF:  %.3f\n", ac[51]))
  cat(sprintf("  ESS:         %.1f / %d (%.1f%%)\n",
              ess, length(features), 100*ess/length(features)))

  invisible(list(features = features, acf = ac, ess = ess))
}

# -------------------------------------------------------
# Application to your problem:
# Sample tables at each polling place j and aggregate
# to SA1-level theta_{kp}
# -------------------------------------------------------
sample_theta_burnside <- function(A_raw, V_counts,
                                   B           = 1000L,
                                   reps_per_pp = 2000L,
                                   thin        = 10L,
                                   burnin      = 200L,
                                   n_cores     = parallel::detectCores()-1) {
  J  <- nrow(A_raw); K <- ncol(A_raw); P <- ncol(V_counts)
  n_k  <- colSums(A_raw)
  B_mat <- t(sweep(A_raw, 2, n_k, "/"))   # K x J

  cat(sprintf("Burnside sampler: J=%d PPs, B=%d samples per PP\n", J, B))

  # Sample each polling place independently in parallel
  pp_results <- parallel::mclapply(
    seq_len(J),
    function(j) {
      active_k <- which(A_raw[j,] > 0)
      n_active <- length(active_k)
      if (n_active == 0) return(NULL)

      # Starting table: PRAE = outer product of marginals / n_j
      # (maximum entropy / Sinkhorn fixed point -- best interior point)
      a_j   <- A_raw[j, active_k]
      v_j   <- V_counts[j,]
      n_j   <- sum(a_j)

      # Round PRAE to nearest integer table preserving marginals
      # Use largest remainder method on each row
      T0 <- matrix(0L, n_active, P)
      for (i in seq_len(n_active)) {
        raw       <- a_j[i] * v_j / n_j
        T0[i,]   <- as.integer(floor(raw))
      }
      # Fix column sums via largest remainder
      for (p in seq_len(P)) {
        deficit <- v_j[p] - sum(T0[,p])
        if (deficit > 0) {
          # Add to rows with largest fractional parts
          fracs   <- a_j * v_j[p] / n_j - floor(a_j * v_j[p] / n_j)
          add_idx <- order(fracs, decreasing=TRUE)[seq_len(deficit)]
          T0[add_idx, p] <- T0[add_idx, p] + 1L
        }
      }

      # Verify marginals
      if (any(rowSums(T0) != a_j) || any(colSums(T0) != v_j)) {
        # Fall back to sequential filling
        T0 <- matrix(0L, n_active, P)
        r_w <- as.integer(a_j); c_w <- as.integer(v_j)
        for (i in seq_len(n_active - 1)) {
          for (p in seq_len(P - 1)) {
            l <- max(0L, c_w[p] - sum(r_w[(i+1):n_active]))
            u <- min(c_w[p], r_w[i])
            T0[i,p] <- sample(l:u, 1L)
            r_w[i]  <- r_w[i]  - T0[i,p]
            c_w[p]  <- c_w[p]  - T0[i,p]
          }
          T0[i,P] <- r_w[i]; c_w[P] <- c_w[P] - r_w[i]
        }
        T0[n_active,] <- c_w
      }

      # Run Burnside chain
      Tables <- lumped_burnside(T0,
                                 reps    = reps_per_pp,
                                 thin    = thin,
                                 burnin  = burnin,
                                 verbose = FALSE)
      # Tables: B x n_active x P

      # Select B samples (subsample if more available)
      n_avail <- dim(Tables)[1]
      idx     <- if (n_avail >= B)
                   round(seq(1, n_avail, length.out = B))
                 else
                   sample(n_avail, B, replace = TRUE)

      list(
        tables   = Tables[idx,,],   # B x n_active x P counts
        active_k = active_k
      )
    },
    mc.cores = n_cores
  )

  # Aggregate: theta_{kp} = sum_j B_{kj} * theta_{jkp}
  theta_k <- array(0, c(B, K, P))

  for (j in seq_len(J)) {
    res_j <- pp_results[[j]]
    if (is.null(res_j)) next
    active_k <- res_j$active_k

    for (b in seq_len(B)) {
      for (ii in seq_along(active_k)) {
        k    <- active_k[ii]
        b_kj <- B_mat[k, j]
        a_jk <- A_raw[j, k]
        if (a_jk == 0) next
        for (p in seq_len(P)) {
          theta_k[b, k, p] <- theta_k[b, k, p] +
            b_kj * res_j$tables[b, ii, p] / a_jk
        }
      }
    }
  }

  theta_k
}

# -------------------------------------------------------
# Quick test
# -------------------------------------------------------
if (FALSE) {
  # Small test table
  T0 <- matrix(c(10L, 5L, 3L,
                  2L,  8L, 6L,
                  4L,  1L, 9L),
               nrow = 3, ncol = 3, byrow = TRUE)

  cat("Starting table:\n"); print(T0)
  cat("Row sums:", rowSums(T0), "\n")
  cat("Col sums:", colSums(T0), "\n\n")

  # One step
  T1 <- lumped_burnside_step(T0)
  cat("After one step:\n"); print(T1)
  cat("Row sums:", rowSums(T1), "-- should equal", rowSums(T0), "\n")
  cat("Col sums:", colSums(T1), "-- should equal", colSums(T0), "\n\n")

  # Short chain for mixing check
  diag <- mixing_diagnostic(T0, reps = 5000L, thin = 1L, burnin = 200L)

  # Apply to your data
  # theta_k <- sample_theta_burnside(A_star, V_counts, B = 500L)
}

load(here("data/t_wentworth_mat_adjusted.RData"), verbose = TRUE)

set.seed(42)

J <- nrow(A_raw); K <- ncol(A_raw); P <- ncol(V_counts)
n_j <- rowSums(A_raw); n_k <- colSums(A_raw)

theta_k <- sample_theta_burnside(A_raw, V_counts, B = 500L)

save(theta_k, file = here("data/2025/Wentworth/theta_k_burnside.RData"))