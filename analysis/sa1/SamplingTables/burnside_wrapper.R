# burnside C wrapper
library(here)
library(tidyverse)
library(parallel)

system("R CMD SHLIB -o analysis/sa1/SamplingTables/burnside_contingency.so analysis/sa1/SamplingTables/burnside_contingency.c")  # compile the C code into a shared library
dyn.load(here("analysis/sa1/SamplingTables/burnside_contingency.so"))  # load the shared library
lumped_burnside_step_c <- function(T0) {
  storage.mode(T0) <- "integer"
  .Call("lumped_burnside_step_c", T0)
}

lumped_burnside_c <- function(T0, reps = 10000L, thin = 1L, burnin = 0L) {
  storage.mode(T0) <- "integer"
  .Call("lumped_burnside_c", T0,
        as.integer(reps), as.integer(thin), as.integer(burnin))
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
      Tables <- lumped_burnside_c(T0,
                                 reps    = reps_per_pp,
                                 thin    = thin,
                                 burnin  = burnin)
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

  cat("sampling done, aggregating ...\n")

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

theta_k <- sample_theta_burnside(A_raw, V_counts, reps_per_pp = 5000L,  B = 55000L, burnin = 1000L, thin = 10L)

save(theta_k, file = here("data/2025/Wentworth/theta_k_burnside.RData"))

