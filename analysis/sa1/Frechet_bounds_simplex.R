# Frechet bounds

library(tidyverse)
library(here)
library(furrr)

load(here("data/t_wentworth_mat_adjusted.RData"), verbose = TRUE)
y <- V_counts / rowSums(V_counts)

A_star <- A_raw / rowSums(A_raw)
n_k <- colSums(A_raw)
n_j <- rowSums(A_raw)

frechet_bounds_simplex <- function(A_star, V_counts, tol = 1e-8, n_workers = parallelly::availableCores()) {
  # A_star:   J x K adjusted row-normalised allocation matrix
  # V_counts: J x P observed vote counts
  
  J <- nrow(A_star); K <- ncol(A_star); P <- ncol(V_counts)
  KP <- K * P
  n_j <- rowSums(V_counts)
  Y   <- sweep(V_counts, 1, n_j, "/")

  # Forward model constraint: (I_P kron A_star) vec(Theta) = vec(Y)
  fwd <- Matrix::kronecker(
    Matrix::Diagonal(P),
    Matrix::Matrix(A_star, sparse = TRUE))       # JP x KP

  # Simplex constraint: (1_P' kron I_K) vec(Theta) = 1_K
  simp <- Matrix::kronecker(
    Matrix::Matrix(t(rep(1, P)), sparse = TRUE),
    Matrix::Diagonal(K))                          # K x KP

  # Stack constraints
  A_con <- rbind(fwd, simp)
  lhs   <- c(as.vector(Y), rep(1, K))
  rhs   <- lhs
  lower <- rep(0, KP)
  upper <- rep(1, KP)

  cat(sprintf("Computing simplex-constrained Frechet bounds on %d workers...\n", n_workers))
  cat(sprintf("  %d SA1s x %d parties = %d bound pairs\n\n", K, P, K * P))

  # Build index grid over all (k, p) pairs
  grid <- expand.grid(k = 1:K, p = 1:P)

  plan(multisession, workers = n_workers)

  results <- furrr::future_map(
    seq_len(nrow(grid)),
    function(i) {
      k   <- grid$k[i]
      p   <- grid$p[i]
      idx <- (p - 1) * K + k

      obj      <- rep(0, KP)
      obj[idx] <- 1
      res_lb <- highs::highs_solve(
        L = obj, A = A_con, lhs = lhs, rhs = rhs, lower = lower, upper = upper
      )

      obj[idx] <- -1
      res_ub <- highs::highs_solve(
        L = obj, A = A_con, lhs = lhs, rhs = rhs, lower = lower, upper = upper
      )

      list(
        k     = k,
        p     = p,
        lower = if (res_lb$info$primal_solution_status == "Feasible") res_lb$info$objective_function_value else NA_real_,
        upper = if (res_ub$info$primal_solution_status == "Feasible") -res_ub$info$objective_function_value else NA_real_
      )
    },
    .options = furrr_options(seed = TRUE)
  )

  plan(sequential)

  # Collect results
  bounds_df <- data.frame(
    sa1   = sapply(results, `[[`, "k"),
    party = colnames(V_counts)[sapply(results, `[[`, "p")],
    lower = sapply(results, `[[`, "lower"),
    upper = sapply(results, `[[`, "upper")
  )
  bounds_df$width <- bounds_df$upper - bounds_df$lower

  # Summary
  cat("\nSimplex-constrained bound width summary by party:\n")
  for (p in seq_len(P)) {
    w <- bounds_df$width[bounds_df$party == colnames(V_counts)[p]]
    cat(sprintf(
      "  %s: mean=%.3f  median=%.3f  min=%.3f  max=%.3f\n",
      colnames(V_counts)[p], mean(w, na.rm = TRUE),
      median(w, na.rm = TRUE), min(w, na.rm = TRUE), max(w, na.rm = TRUE)
    ))
  }
  
  invisible(bounds_df)
}

z <- frechet_bounds_simplex(A_star, V_counts)