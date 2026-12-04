# Fit teal_model.stan (scalar Teal model) from the saved data bundle and save
# compact outputs. Self-contained: needs only model_data_bundle.rds, teal_model.stan,
# cmdstanr and a working CmdStan.
#
# Run:  Rscript analysis/sa1/run_teal_stan.R [chains] [iter_warmup] [iter_sampling]
#
# Reference timing (CmdStan 2.38, M1 Max laptop under other load, 4 Dec 2026):
# 4 chains x (1000 warmup + 1000 sampling), adapt_delta 0.95: 4.3 to 6.5 minutes per chain,
# about 1 ms per gradient, treedepth 7-8, no divergences, max rhat 1.005.

library(here)
library(cmdstanr)
library(posterior)

args   <- as.integer(commandArgs(trailingOnly = TRUE))
chains <- if (length(args) >= 1) args[1] else 4L
warmup <- if (length(args) >= 2) args[2] else 1000L
sampling <- if (length(args) >= 3) args[3] else 1000L

b <- readRDS(here("analysis/sa1/model_data_bundle.rds"))
A <- b$A_raw
pairs <- which(A > 0, arr.ind = TRUE)
n_k <- colSums(A)

stan_data <- list(
  J = nrow(A), K = ncol(A), Q = ncol(b$Z_with_intercept), N_active = nrow(pairs),
  n_venue_types = length(unique(b$venue_type)),
  active_j = as.integer(pairs[, 1]), active_k = as.integer(pairs[, 2]),
  A_jk = as.numeric(A[pairs]),
  y_teal = as.integer(b$V_counts[, "Teal"]), n_j = as.integer(rowSums(A)),
  venue_type = as.integer(b$venue_type), X = unname(b$Z_with_intercept),
  n_k = as.integer(n_k),
  sigma_beta = 2.0, sigma_sigma = 1.0, sigma_omega = 1.0, sigma_delta = 0.5
)

mod <- cmdstan_model(here("analysis/sa1/teal_model.stan"))
t0 <- Sys.time()
fit <- mod$sample(
  data = stan_data, chains = chains, parallel_chains = chains,
  iter_warmup = warmup, iter_sampling = sampling,
  adapt_delta = 0.95, init = 0.5, seed = 3817L, refresh = 200L
)
cat("Wall time:", format(Sys.time() - t0), "\n")
print(fit$diagnostic_summary())
print(fit$summary(c("beta", "sigma", "omega", "delta_free", "theta_division")))

# inv_logit(alpha_k) is the SA1's latent ordinary-venue share, not its realised vote share.
# The realised share is the turnout-weighted average of the cell-level shares theta_jk.
theta_jk <- fit$draws("theta_jk", format = "draws_matrix")
W <- Matrix::sparseMatrix(i = seq_len(nrow(pairs)), j = pairs[, 2],
                          x = A[pairs] / n_k[pairs[, 2]], dims = c(nrow(pairs), ncol(A)))
theta_k_realised <- as.matrix(unclass(theta_jk) %*% W)
colnames(theta_k_realised) <- colnames(A)

dir.create(here("analysis/sa1/stan_output"), showWarnings = FALSE)
saveRDS(
  list(
    summary = fit$summary(c("beta", "sigma", "omega", "delta_free", "theta_division", "theta_k")),
    diagnostics = fit$diagnostic_summary(),
    theta_k_latent = fit$draws("theta_k", format = "draws_matrix"),
    theta_k_realised = theta_k_realised,
    time = fit$time()
  ),
  here("analysis/sa1/stan_output/teal_fit_cmdstanr.rds")
)
