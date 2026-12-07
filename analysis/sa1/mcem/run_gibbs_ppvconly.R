# Variant of the reported model (linear_booth) with polling place effects at PPVCs only.
# Election-day polling places (and the other tallies grouped with them) have b_j = 0, as
# postal and absent already do. Tau then rests on 10 PPVCs (one of them, EAV, with 19
# votes), so with an inverse-Wishart prior on P + 1 d.f. it will be strongly prior-influenced.
#
# Kept separate from run_gibbs_real.R so that script is not edited while chains are running.
# Seeds, starting scales and output format match run_gibbs_real.R.
#
# Run:  Rscript analysis/sa1/mcem/run_gibbs_ppvconly.R chain [n_iter] [n_warmup] [thin]

suppressMessages(library(here))
source(here("analysis/sa1/mcem/gibbs_sa1.R"))
gs_load_so()

args     <- commandArgs(trailingOnly = TRUE)
chain    <- as.integer(args[1])
n_iter   <- if (length(args) >= 2) as.integer(args[2]) else 60000L
n_warmup <- if (length(args) >= 3) as.integer(args[3]) else 10000L
thin     <- if (length(args) >= 4) as.integer(args[4]) else 20L
out_dir  <- here("analysis/sa1/mcem/gibbs_real")

b <- readRDS(here("analysis/sa1/model_data_bundle.rds"))
parties <- c(setdiff(colnames(b$V_counts), "Teal"), "Teal")
Z   <- b$Z_with_intercept
dat <- gs_data(b$A_raw, b$V_counts[, parties], Z, b$venue_type)
dat$bfree <- which(b$venue_type == 2L)          # venue types: 1 ordinary, 2 PPVC, 3 postal, 4 absent
stopifnot(length(dat$bfree) == 10L, all(grepl("PPVC", rownames(b$A_raw)[dat$bfree])))
cat(sprintf("%s  linear_booth, polling place effects at %d PPVCs only, chain %d, %d sweeps\n",
            format(Sys.time(), "%H:%M:%S"), length(dat$bfree), chain, n_iter))

prior <- list(nu0 = NULL, sd_sigma = 0.5, sd_omega = 0.5)
set.seed(c(1873L, 5526L, 2947L, 8061L)[chain] + 31L)
t0 <- Sys.time()
f  <- gibbs_sa1(dat, n_iter = n_iter, n_warmup = n_warmup, thin = thin, prior = prior,
                init_scale = c(0.3, 1, 2, 4)[chain], booth_effect = TRUE, verbose = max(1L, n_iter %/% 10L))
secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))

q <- function(a) list(mean = apply(a, c(2, 3), mean), lo = apply(a, c(2, 3), quantile, 0.025),
                      hi = apply(a, c(2, 3), quantile, 0.975))
saveRDS(list(
  surface = "linear_booth", chain = chain, n_iter = n_iter, n_warmup = n_warmup, thin = thin,
  seconds = secs, design_cols = colnames(Z), parties = parties, n_k = dat$n_k, bfree = dat$bfree,
  realised = f$realised, latent = q(f$latent), g_mean = Z %*% apply(f$B, c(2, 3), mean),
  Sigma = f$Sigma, Omega = f$Omega, Delta = f$Delta, B = f$B, Tau = f$Tau, b = f$b,
  trace = f$trace, accept = f$accept, tune = f$tune, prior = f$prior
), file.path(out_dir, sprintf("linear_booth_ppvconly_chain%d.rds", chain)))
cat(sprintf("%s  done in %.0f s\n", format(Sys.time(), "%H:%M:%S"), secs))
