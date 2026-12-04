# gibbs_sampler.R -----------------------------------------------------
# Data augmentation Gibbs sampler for ecological inference.
#
# Model:
#   y_{jk} ~ Multinomial(A_{jk}, theta_k)        [latent]
#   V_j     = sum_k y_{jk}                        [observed exactly]
#   theta_k ~ Dirichlet(alpha)                    [prior]
#
# Gibbs steps:
#   1. theta_k | y  ~ Dirichlet(alpha + sum_j y_{jk})   [conjugate]
#   2. y_{jk} | theta, V_j  -- sequential allocation
#      (approximate: last SA1 gets the remainder, enforcing sum = V_j)

library(here)
library(tidyverse)

# --------------------------------------------------------------------
# Sample y_{jk} | theta, V_j  for a single polling place j
# --------------------------------------------------------------------
sample_y_j <- function(V_j, A_jk_vec, Theta, sa1_idx) {
  P     <- length(V_j)
  n_sa1 <- length(sa1_idx)
  y_j   <- matrix(0L, nrow = n_sa1, ncol = P)
  remain <- V_j
  ord <- sample(n_sa1)
  for (ii in seq_len(n_sa1 - 1L)) {
    i    <- ord[ii]
    k    <- sa1_idx[i]
    n_ik <- A_jk_vec[i]
    if (n_ik == 0L) next
    prob    <- Theta[k, ]
    prob    <- prob / sum(prob)
    draw    <- as.integer(rmultinom(1L, n_ik, prob))
    draw    <- pmin(draw, remain)
    draw[P] <- n_ik - sum(draw[-P])
    draw[P] <- max(draw[P], 0L)
    y_j[i, ] <- draw
    remain   <- pmax(remain - draw, 0L)
  }
  y_j[ord[n_sa1], ] <- remain
  y_j
}

# --------------------------------------------------------------------
# Main Gibbs sampler
# --------------------------------------------------------------------
gibbs_ecological <- function(A, V,
                              alpha    = NULL,
                              n_iter   = 1000L,
                              n_burnin = 500L,
                              thin     = 1L,
                              seed     = 42L) {
  set.seed(seed)
  J <- nrow(A); K <- ncol(A); P <- ncol(V)
  if (is.null(alpha)) alpha <- rep(1, P)
  stopifnot(length(alpha) == P)

  pp_sa1  <- lapply(seq_len(J), function(j) which(A[j, ] > 0))
  pp_aval <- lapply(seq_len(J), function(j) as.integer(round(A[j, pp_sa1[[j]]])))

  elec_share <- colSums(V) / sum(V)
  Theta      <- matrix(rep(elec_share, K), nrow = K, ncol = P, byrow = TRUE)

  y <- lapply(seq_len(J), function(j) {
    idx  <- pp_sa1[[j]]
    aval <- pp_aval[[j]]
    mat  <- round(outer(aval, elec_share))
    for (p in seq_len(P)) {
      d <- V[j, p] - sum(mat[, p])
      if (d != 0 && nrow(mat) > 0) mat[1, p] <- mat[1, p] + d
    }
    mat <- pmax(mat, 0L)
    storage.mode(mat) <- "integer"
    mat
  })

  total_iter <- n_burnin + n_iter * thin
  Theta_out  <- array(0.0, dim = c(n_iter, K, P))
  store_i    <- 0L

  cat(sprintf("Gibbs: K=%d SA1s, J=%d PPs, P=%d parties\n", K, J, P))
  cat(sprintf("Iters: %d burnin + %d kept (thin=%d) = %d total\n",
              n_burnin, n_iter, thin, total_iter))
  t0 <- proc.time()

  for (iter in seq_len(total_iter)) {

    # Step 1: theta_k | y
    suff <- matrix(0.0, nrow = K, ncol = P)
    for (j in seq_len(J))
      suff[pp_sa1[[j]], ] <- suff[pp_sa1[[j]], ] + y[[j]]
    for (k in seq_len(K)) {
      g         <- rgamma(P, shape = alpha + suff[k, ], rate = 1)
      Theta[k,] <- g / sum(g)
    }

    # Step 2: y_{jk} | theta, V_j
    for (j in seq_len(J)) {
      idx <- pp_sa1[[j]]
      if (length(idx) == 0L) next
      y[[j]] <- sample_y_j(
        V_j      = as.integer(V[j, ]),
        A_jk_vec = pp_aval[[j]],
        Theta    = Theta,
        sa1_idx  = idx
      )
    }

    if (iter > n_burnin && ((iter - n_burnin) %% thin) == 0L) {
      store_i              <- store_i + 1L
      Theta_out[store_i,,] <- Theta
    }

    if (iter %% 100L == 0L) {
      el <- (proc.time() - t0)["elapsed"]
      cat(sprintf("  iter %d / %d  (%.1fs, ~%.0fs left)\n",
                  iter, total_iter, el, (total_iter - iter) / (iter / el)))
    }
  }

  el <- (proc.time() - t0)["elapsed"]
  cat(sprintf("Done. %.1fs total (%.3fs/iter)\n", el, el / total_iter))
  list(Theta = Theta_out[seq_len(store_i),,,drop=FALSE], alpha = alpha, n_iter = store_i)
}

# --------------------------------------------------------------------
# Diagnostics
# --------------------------------------------------------------------
summarise_gibbs <- function(fit, V, A, party_names = NULL) {
  Theta_out  <- fit$Theta
  P <- dim(Theta_out)[3]
  if (is.null(party_names)) party_names <- paste0("P", seq_len(P))
  Theta_mean <- apply(Theta_out, c(2, 3), mean)
  Theta_sd   <- apply(Theta_out, c(2, 3), sd)
  Theta_lo   <- apply(Theta_out, c(2, 3), quantile, 0.025)
  Theta_hi   <- apply(Theta_out, c(2, 3), quantile, 0.975)
  cat("Posterior mean vote shares (across SA1s):\n")
  print(data.frame(
    party   = party_names,
    min     = round(apply(Theta_mean, 2, min),            3),
    q25     = round(apply(Theta_mean, 2, quantile, 0.25), 3),
    median  = round(apply(Theta_mean, 2, median),         3),
    q75     = round(apply(Theta_mean, 2, quantile, 0.75), 3),
    max     = round(apply(Theta_mean, 2, max),            3),
    mean_sd = round(colMeans(Theta_sd),                   4)
  ), row.names = FALSE)
  cat(sprintf("\nProportion SA1s any party > 90%%: %.3f\n",
              mean(apply(Theta_mean, 1, max) > 0.90)))
  cat(sprintf("Proportion SA1s informal < 1%%:   %.3f\n",
              mean(Theta_mean[, P] < 0.01)))
  A_norm <- sweep(A, 1, rowSums(A), "/")
  V_norm <- sweep(V, 1, rowSums(V), "/")
  cat(sprintf("Fwd equation residual max abs: %.4f\n",
              max(abs(A_norm %*% Theta_mean - V_norm))))
  invisible(list(mean = Theta_mean, sd = Theta_sd, lo = Theta_lo, hi = Theta_hi))
}

# --------------------------------------------------------------------
# Run
# --------------------------------------------------------------------
load(here("data/t_wentworth_mat_adjusted.RData"), verbose = TRUE)
A_star <- res$A_star
A_star[A_star < .Machine$double.eps] <- 0
alpha_prior <- colSums(V_counts) / sum(V_counts)

fit_gibbs <- gibbs_ecological(
  A        = A_star,
  V        = V_counts,
  alpha    = alpha_prior,
  n_iter   = 1000L,
  n_burnin = 500L,
  thin     = 1L,
  seed     = 42L
)

diag_gibbs <- summarise_gibbs(fit_gibbs, V_counts, A_star,
                               party_names = colnames(V_counts))
