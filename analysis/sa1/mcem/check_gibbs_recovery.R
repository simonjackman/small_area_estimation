# Recovery check for gibbs_sa1(): simulate elections with known Sigma and Omega,
# fit, and compare the posterior with the truth (variance components, SA1 shares,
# interval coverage).
#
# The true mean surface is linear in the covariates (least-squares fit to the current
# MCEM surface); venue offsets are those of the current MCEM fit.
#
# Run:  Rscript analysis/sa1/mcem/check_gibbs_recovery.R [n_iter] [n_warmup] [tag] [prior_sd]

suppressMessages({ library(here); library(parallel) })
source(here("analysis/sa1/mcem/gibbs_sa1.R"))
gs_load_so()

args     <- commandArgs(trailingOnly = TRUE)
n_iter   <- if (length(args) >= 1) as.integer(args[1]) else 6000L
n_warmup <- if (length(args) >= 2) as.integer(args[2]) else 2000L
tag      <- if (length(args) >= 3) args[3] else "default"
prior_sd <- if (length(args) >= 4) as.numeric(args[4]) else 0.5
out_file <- here(sprintf("analysis/sa1/mcem/gibbs_recovery_%s.rds", tag))

b <- readRDS(here("analysis/sa1/model_data_bundle.rds"))
load(here("analysis/sa1/mcem/mcem_fit.RData"))
parties <- c(setdiff(colnames(b$V_counts), "Teal"), "Teal")
dat0 <- gs_data(b$A_raw, b$V_counts[, parties], b$Z_with_intercept, b$venue_type)
Z <- b$Z_with_intercept; K <- dat0$K; P <- dat0$P; Pm1 <- P - 1L
B_true <- solve(crossprod(Z), crossprod(Z, fit$Eta_k))
g_true <- Z %*% B_true

scenarios <- list(
  list(label = "Sigma as fitted, Omega as fitted", s = 1,  o = 1),
  list(label = "Sigma SD x5, Omega as fitted",     s = 5,  o = 1),
  list(label = "Sigma SD x10, Omega as fitted",    s = 10, o = 1),
  list(label = "Sigma SD x5, Omega SD x3",         s = 5,  o = 3)
)

run_one <- function(i) {
  sc <- scenarios[[i]]
  set.seed(9040L + i)
  Sigma <- sc$s^2 * fit$sigma; Omega <- sc$o^2 * fit$omega
  eta_k  <- g_true + matrix(rnorm(K * Pm1), K, Pm1) %*% chol(Sigma)
  eta_jk <- eta_k[dat0$ck, ] + t(fit$Delta)[dat0$cv, ] +
    matrix(rnorm(dat0$N * Pm1), dat0$N, Pm1) %*% chol(Omega)
  th <- gs_softmax(eta_jk)
  y  <- t(vapply(seq_len(dat0$N), function(n) as.numeric(rmultinom(1, dat0$cn[n], th[n, ])), numeric(P)))
  V  <- rowsum(y, dat0$cj); dimnames(V) <- list(rownames(b$A_raw), parties)
  dat <- gs_data(b$A_raw, V, Z, b$venue_type)
  t0  <- Sys.time()
  f   <- gibbs_sa1(dat, n_iter = n_iter, n_warmup = n_warmup, verbose = 0L,
                   prior = list(nu0 = NULL, sd_sigma = prior_sd, sd_omega = prior_sd))
  q <- function(a) list(mean = apply(a, c(2, 3), mean), lo = apply(a, c(2, 3), quantile, 0.025),
                        hi = apply(a, c(2, 3), quantile, 0.975))
  big <- order(-dat$n_k)[1:6]
  list(label = sc$label, Sigma_true = Sigma, Omega_true = Omega, Delta_true = fit$Delta, B_true = B_true,
       share_true = rowsum(y, dat0$ck) / dat0$n_k, theta_true = gs_softmax(eta_k),
       realised = q(f$realised), latent = q(f$latent),
       Sigma_sd = t(apply(f$Sigma, 1, function(S) sqrt(diag(S)))),
       Omega_sd = t(apply(f$Omega, 1, function(S) sqrt(diag(S)))),
       Delta = q(f$Delta), B = q(f$B), trace = f$trace, accept = f$accept, tune = f$tune,
       share_trace = f$realised[, big, c(4, P)], seconds = as.numeric(difftime(Sys.time(), t0, units = "secs")))
}

res <- mclapply(seq_along(scenarios), run_one, mc.cores = length(scenarios), mc.set.seed = FALSE)
saveRDS(list(results = res, parties = parties, n_k = dat0$n_k, n_iter = n_iter, n_warmup = n_warmup,
             prior_sd = prior_sd), out_file)
for (r in res) {
  if (inherits(r, "try-error")) { cat("FAILED:", r, "\n"); next }
  cat(sprintf("%-34s %4.0f s  Sigma SD true %.2f post %.2f | Omega SD true %.2f post %.2f\n", r$label, r$seconds,
              sqrt(mean(diag(r$Sigma_true))), sqrt(mean(r$Sigma_sd^2)),
              sqrt(mean(diag(r$Omega_true))), sqrt(mean(r$Omega_sd^2))))
}
