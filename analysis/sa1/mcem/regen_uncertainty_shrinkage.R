# Regenerate shrinkage-level uncertainty for the current MCEM fit (mcem_fit.RData).
#
# Mirrors mcem_uncertainty_shrinkage() in mcem_sa1.R: each replicate draws
# eta_k ~ N(Eta_hat_k, Sigma) and runs one E-step (M = 1). That function reports
# only the shrinkage draw (the E-step output is discarded), so we keep both:
#   draws_shrink : softmax of the shrinkage draw (what mcem_uncertainty returns)
#   draws_imputed: SA1 shares implied by the margin-constrained E-step tables
#
# Function definitions are lifted from mcem_sa1.R by parsing it, because
# sourcing that file runs top-level code.

library(here)

regen_uncertainty_shrinkage <- function(n_rep = 200L, seed = 4817L) {
  d <- new.env()
  load(here("analysis/sa1/mcem/mcem_fit.RData"), envir = d)
  load(here("data/t_wentworth_mat_adjusted.RData"), envir = d)
  fit <- d$fit; A_raw <- d$A_raw; V_counts <- d$V_counts

  # The fit was run with Teal moved to the last (reference) column
  teal <- which(colnames(V_counts) == "Teal")
  V_counts <- V_counts[, c(setdiff(seq_len(ncol(V_counts)), teal), teal)]
  parties <- colnames(V_counts)

  fn <- new.env()
  keep <- c("softmax_rows", "logit_from_theta", "venue_map", "classify_venue",
            "estep_polling_place", "weighted_table_sample", "estep",
            "draw_theta_shrinkage", "pool_ci")
  for (ex in parse(here("analysis/sa1/mcem/mcem_sa1.R"))) {
    if (is.call(ex) && identical(ex[[1]], as.name("<-")) &&
        deparse(ex[[2]])[1] %in% keep) eval(ex, envir = fn)
  }
  venue_type <- fn$venue_map[fn$classify_venue(rownames(A_raw))]
  stopifnot(!anyNA(venue_type), ncol(fit$Delta) == length(unique(venue_type)))

  K <- ncol(A_raw); P <- ncol(V_counts)
  dn <- list(NULL, colnames(A_raw), parties)
  draws_shrink  <- array(NA_real_, c(n_rep, K, P), dimnames = dn)
  draws_imputed <- array(NA_real_, c(n_rep, K, P), dimnames = dn)

  set.seed(seed)
  for (b in seq_len(n_rep)) {
    Theta_b <- fn$draw_theta_shrinkage(fit$Eta_k, fit$sigma)
    Eta_b   <- t(apply(Theta_b, 1, fn$logit_from_theta))
    e <- fn$estep(A_raw, V_counts, Eta_b, fit$Delta, venue_type,
                  fit$omega, M = 1L, cl = NULL)
    draws_shrink[b, , ]  <- Theta_b
    draws_imputed[b, , ] <- e$y_kp / rowSums(e$y_kp)
  }

  list(
    parties       = parties,
    n_k           = colSums(A_raw),
    theta_hat     = structure(fit$Theta_k, dimnames = dn[2:3]),
    draws_shrink  = draws_shrink,
    draws_imputed = draws_imputed,
    shrink        = fn$pool_ci(draws_shrink, K, P)[-1],
    imputed       = fn$pool_ci(draws_imputed, K, P)[-1],
    n_rep = n_rep, seed = seed
  )
}
