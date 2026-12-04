# Does an omitted booth effect inflate Sigma and Omega, and does gibbs_sa1(booth_effect = TRUE)
# recover the truth? Simulate elections WITH booth effects (SD 0.25 on every log-odds), then fit
# each dataset twice: without and with the booth effect.
#
# Run:  Rscript analysis/sa1/mcem/check_gibbs_booth_recovery.R [n_iter] [n_warmup]

suppressMessages({ library(here); library(parallel) })
source(here("analysis/sa1/mcem/gibbs_sa1.R"))
gs_load_so()
args     <- commandArgs(trailingOnly = TRUE)
n_iter   <- if (length(args) >= 1) as.integer(args[1]) else 6000L
n_warmup <- if (length(args) >= 2) as.integer(args[2]) else 2000L

b <- readRDS(here("analysis/sa1/model_data_bundle.rds"))
load(here("analysis/sa1/mcem/mcem_fit.RData"))
parties <- c(setdiff(colnames(b$V_counts), "Teal"), "Teal")
dat0 <- gs_data(b$A_raw, b$V_counts[, parties], b$Z_with_intercept, b$venue_type)
Z <- b$Z_with_intercept; K <- dat0$K; P <- dat0$P; Pm1 <- P - 1L
g_true <- Z %*% solve(crossprod(Z), crossprod(Z, fit$Eta_k))
tau_sd <- 0.25

grid <- expand.grid(booth_fit = c(FALSE, TRUE), s = c(1, 5))
run_one <- function(i) {
  s <- grid$s[i]
  set.seed(6600L + s)                      # same data for the two fits of a scenario
  Sigma <- s^2 * fit$sigma; Omega <- fit$omega
  eta_k <- g_true + matrix(rnorm(K * Pm1), K, Pm1) %*% chol(Sigma)
  bj <- matrix(0, dat0$J, Pm1); bj[dat0$bfree, ] <- rnorm(length(dat0$bfree) * Pm1, 0, tau_sd)
  eta_jk <- eta_k[dat0$ck, ] + t(fit$Delta)[dat0$cv, ] + bj[dat0$cj, ] +
    matrix(rnorm(dat0$N * Pm1), dat0$N, Pm1) %*% chol(Omega)
  th <- gs_softmax(eta_jk)
  y  <- t(vapply(seq_len(dat0$N), function(n) as.numeric(rmultinom(1, dat0$cn[n], th[n, ])), numeric(P)))
  V  <- rowsum(y, dat0$cj); dimnames(V) <- list(rownames(b$A_raw), parties)
  dat <- gs_data(b$A_raw, V, Z, b$venue_type)
  set.seed(7700L + i)
  f <- gibbs_sa1(dat, n_iter = n_iter, n_warmup = n_warmup, verbose = 0L, booth_effect = grid$booth_fit[i])
  share_true <- rowsum(y, dat0$ck) / dat0$n_k
  lo <- apply(f$realised, c(2, 3), quantile, 0.025); hi <- apply(f$realised, c(2, 3), quantile, 0.975)
  rms <- function(A) apply(A, 1, function(S) sqrt(mean(diag(S))))
  big <- dat$n_k > 20
  list(booth_fit = grid$booth_fit[i], Sigma_true = sqrt(mean(diag(Sigma))), Omega_true = sqrt(mean(diag(Omega))),
       Sigma = rms(f$Sigma), Omega = rms(f$Omega), Tau = if (grid$booth_fit[i]) rms(f$Tau) else NA,
       b_cor = if (grid$booth_fit[i]) cor(as.vector(apply(f$b, c(2, 3), mean)[dat$bfree, ]), as.vector(bj[dat$bfree, ])) else NA,
       cover = mean((share_true >= lo & share_true <= hi)[big, ]),
       width_teal = median((hi - lo)[big, P]), width_lp = median((hi - lo)[big, 4]), accept = f$accept)
}
res <- mclapply(seq_len(nrow(grid)), run_one, mc.cores = nrow(grid), mc.set.seed = FALSE)
saveRDS(list(results = res, tau_sd = tau_sd, n_iter = n_iter), here("analysis/sa1/mcem/gibbs_booth_recovery.rds"))
q <- function(x) sprintf("%.2f [%.2f, %.2f]", mean(x), quantile(x, .025), quantile(x, .975))
for (r in res) {
  if (!is.list(r)) { cat("FAILED:", r, "\n"); next }
  cat(sprintf("true Sigma %.2f Omega %.2f Tau %.2f | fit %-13s | Sigma %s Omega %s Tau %s | cover %.2f | Teal width %.0f pts, LP %.0f | cor(b) %.2f\n",
              r$Sigma_true, r$Omega_true, tau_sd, if (r$booth_fit) "with booth" else "without booth", q(r$Sigma), q(r$Omega),
              if (r$booth_fit) q(r$Tau) else "-", r$cover, 100 * r$width_teal, 100 * r$width_lp, r$b_cor))
}
