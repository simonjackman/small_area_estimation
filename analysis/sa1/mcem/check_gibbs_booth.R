# Simulation check for the booth effect in gibbs_sa1().
#
# One election is simulated WITH booth effects (SD 0.25 on every log-odds), an SA1-level
# SD of about 0.55 and a cell-level SD of about 0.38. It is then fitted with and without
# the booth effect, to see (a) whether Tau is recovered and (b) what omitting the booth
# effect does to Sigma, Omega and the SA1 intervals.
#
# Run:  Rscript analysis/sa1/mcem/check_gibbs_booth.R fit_booth(0/1) [n_iter] [n_warmup]

suppressMessages(library(here))
source(here("analysis/sa1/mcem/gibbs_sa1.R")); gs_load_so()
args <- commandArgs(trailingOnly = TRUE)
fit_booth <- args[1] == "1"
n_iter   <- if (length(args) >= 2) as.integer(args[2]) else 20000L
n_warmup <- if (length(args) >= 3) as.integer(args[3]) else 5000L

b <- readRDS(here("analysis/sa1/model_data_bundle.rds")); load(here("analysis/sa1/mcem/mcem_fit.RData"))
parties <- c(setdiff(colnames(b$V_counts), "Teal"), "Teal"); Z <- b$Z_with_intercept
dat0 <- gs_data(b$A_raw, b$V_counts[, parties], Z, b$venue_type)
K <- dat0$K; P <- dat0$P; Pm1 <- P - 1L
g <- Z %*% solve(crossprod(Z), crossprod(Z, fit$Eta_k))
Sigma <- 25 * fit$sigma; Omega <- fit$omega; tau <- 0.25

set.seed(7719L)                                   # same simulated election for both fits
eta_k <- g + matrix(rnorm(K * Pm1), K, Pm1) %*% chol(Sigma)
Beta  <- matrix(rnorm(dat0$J * Pm1, 0, tau), dat0$J, Pm1); Beta[!dat0$free_j, ] <- 0
eta_jk <- eta_k[dat0$ck, ] + t(fit$Delta)[dat0$cv, ] + Beta[dat0$cj, ] +
  matrix(rnorm(dat0$N * Pm1), dat0$N, Pm1) %*% chol(Omega)
th <- gs_softmax(eta_jk)
y  <- t(vapply(seq_len(dat0$N), function(n) as.numeric(rmultinom(1, dat0$cn[n], th[n, ])), numeric(P)))
V  <- rowsum(y, dat0$cj); dimnames(V) <- list(rownames(b$A_raw), parties)
share_true <- rowsum(y, dat0$ck) / dat0$n_k
dat <- gs_data(b$A_raw, V, Z, b$venue_type)

set.seed(if (fit_booth) 3391L else 6127L)
f <- gibbs_sa1(dat, n_iter = n_iter, n_warmup = n_warmup, thin = 10L, booth_effect = fit_booth,
               verbose = n_iter %/% 10L)
rms <- function(A) apply(A, 1, function(S) sqrt(mean(diag(S))))
saveRDS(list(fit_booth = fit_booth, truth = c(sigma = sqrt(mean(diag(Sigma))), omega = sqrt(mean(diag(Omega))), tau = tau),
             sigma = rms(f$Sigma), omega = rms(f$Omega), tau = if (fit_booth) rms(f$Tau) else NULL,
             share_true = share_true, n_k = dat$n_k, Beta_true = Beta,
             Beta_mean = if (fit_booth) apply(f$Beta, c(2, 3), mean) else NULL,
             mean = apply(f$realised, c(2, 3), mean), lo = apply(f$realised, c(2, 3), quantile, 0.025),
             hi = apply(f$realised, c(2, 3), quantile, 0.975), accept = f$accept, trace = f$trace),
        here(sprintf("analysis/sa1/mcem/gibbs_booth_sim_%s.rds", if (fit_booth) "with" else "without")))
