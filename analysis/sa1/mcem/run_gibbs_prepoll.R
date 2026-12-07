# Sensitivity fit: the reported model (linear_booth) with the declaration pre-poll tally
# as its own polling place type (type 5) instead of being grouped with election-day
# polling places. Like postal and absent it is a single division-wide table, so it gets
# an offset and no polling place effect (gs_data() fixes b_j at zero for single-booth types).
#
# Kept separate from run_gibbs_real.R so that script is not edited while chains are running.
# Seeds, starting scales and output format match run_gibbs_real.R.
#
# Run:  Rscript analysis/sa1/mcem/run_gibbs_prepoll.R chain [n_iter] [n_warmup] [thin]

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
venue_type <- b$venue_type
is_prepoll <- rownames(b$A_raw) == "Pre-Poll"
stopifnot(sum(is_prepoll) == 1, venue_type[is_prepoll] == 1L, max(venue_type) == 4L)
venue_type[is_prepoll] <- 5L

Z   <- b$Z_with_intercept
dat <- gs_data(b$A_raw, b$V_counts[, parties], Z, venue_type)
stopifnot(dat$nv == 5L, !which(is_prepoll) %in% dat$bfree)
cat(sprintf("%s  linear_booth, declaration pre-poll as type 5, chain %d, %d sweeps\n",
            format(Sys.time(), "%H:%M:%S"), chain, n_iter))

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
  seconds = secs, design_cols = colnames(Z), parties = parties, n_k = dat$n_k, venue_type = venue_type,
  realised = f$realised, latent = q(f$latent), g_mean = Z %*% apply(f$B, c(2, 3), mean),
  Sigma = f$Sigma, Omega = f$Omega, Delta = f$Delta, B = f$B, Tau = f$Tau, b = f$b,
  trace = f$trace, accept = f$accept, tune = f$tune, prior = f$prior
), file.path(out_dir, sprintf("linear_booth_prepoll_chain%d.rds", chain)))
cat(sprintf("%s  done in %.0f s\n", format(Sys.time(), "%H:%M:%S"), secs))
