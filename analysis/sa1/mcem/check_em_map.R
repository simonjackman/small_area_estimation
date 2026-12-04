# How informative are the booth totals about Sigma and Omega?
#
# For a grid of (Sigma, Omega) scalings, run the Gibbs sampler with the parameters held
# fixed and compute the EM update of each variance component. The ratio update / input
# is 1 at a stationary point of the likelihood; a ratio that stays at 1 over a wide
# range of inputs means the likelihood is flat there (and EM cannot move).
#
# Done for (a) a simulated election with known Sigma, Omega and (b) the real data, with
# the mean surface and venue offsets held at fixed values in both cases.
#
# Run:  Rscript analysis/sa1/mcem/check_em_map.R [n_sweeps] [cores]

suppressMessages({ library(here); library(parallel) })
source(here("analysis/sa1/mcem/gibbs_sa1.R"))
gs_load_so()
args <- commandArgs(trailingOnly = TRUE)
n_sweeps <- if (length(args) >= 1) as.integer(args[1]) else 1000L
cores    <- if (length(args) >= 2) as.integer(args[2]) else 8L
burn <- 300L

b <- readRDS(here("analysis/sa1/model_data_bundle.rds"))
load(here("analysis/sa1/mcem/mcem_fit.RData"))
parties <- c(setdiff(colnames(b$V_counts), "Teal"), "Teal"); Z <- b$Z_with_intercept
dat_real <- gs_data(b$A_raw, b$V_counts[, parties], Z, b$venue_type)
K <- dat_real$K; P <- dat_real$P; Pm1 <- P - 1L
Sigma_ref <- 25 * fit$sigma        # SA1-level SD about 0.55
Omega_ref <- fit$omega             # cell-level SD about 0.38

g_lin <- unname(Z %*% solve(crossprod(Z), crossprod(Z, fit$Eta_k)))
set.seed(9041)
eta_k  <- g_lin + matrix(rnorm(K * Pm1), K, Pm1) %*% chol(Sigma_ref)
eta_jk <- eta_k[dat_real$ck, ] + t(fit$Delta)[dat_real$cv, ] +
  matrix(rnorm(dat_real$N * Pm1), dat_real$N, Pm1) %*% chol(Omega_ref)
th <- gs_softmax(eta_jk)
y  <- t(vapply(seq_len(dat_real$N), function(n) as.numeric(rmultinom(1, dat_real$cn[n], th[n, ])), numeric(P)))
V  <- rowsum(y, dat_real$cj); dimnames(V) <- list(rownames(b$A_raw), parties)
dat_sim <- gs_data(b$A_raw, V, Z, b$venue_type)

grid <- rbind(
  expand.grid(data = "simulated (truth: Sigma x1, Omega x1)", cs = c(0.25, 0.5, 1, 2, 3), co = c(0.5, 1, 2)),
  expand.grid(data = "real", cs = c(0.25, 0.5, 1, 2, 3), co = c(1, 2, 4))
)
grid$data <- as.character(grid$data)

one <- function(i) {
  set.seed(300L + i)
  real <- grid$data[i] == "real"
  dat <- if (real) dat_real else dat_sim
  g   <- if (real) unname(fit$Eta_k) else g_lin
  par <- list(g = g, Sigma = grid$cs[i]^2 * Sigma_ref, Omega = grid$co[i]^2 * Omega_ref, Delta = fit$Delta)
  dv  <- t(fit$Delta)[dat$cv, ]
  st  <- list(eta_k = g, eta_jk = g[dat$ck, ] + dv, y = gs_init_tables(dat))
  st$y <- .Call("table_swap_sweeps", st$y, log(gs_softmax(st$eta_jk)), dat$start, 50L)
  tr <- matrix(NA_real_, n_sweeps, 2)
  for (t in seq_len(n_sweeps)) {
    st <- gs_sweep(st, par, dat)
    tr[t, ] <- c(mean((st$eta_k - g)^2), mean((st$eta_jk - st$eta_k[dat$ck, ] - dv)^2))
  }
  keep <- tr[(burn + 1L):n_sweeps, , drop = FALSE]
  bm <- apply(keep, 2, function(x) { m <- matrix(x[seq_len(100 * (length(x) %/% 100))], nrow = 100); sd(colMeans(m)) / sqrt(ncol(m)) })
  inp <- c(mean(diag(par$Sigma)), mean(diag(par$Omega)))
  data.frame(data = grid$data[i], Sigma_sd_in = sqrt(inp[1]), Omega_sd_in = sqrt(inp[2]),
             Sigma_var_ratio = mean(keep[, 1]) / inp[1], Sigma_ratio_se = bm[1] / inp[1],
             Omega_var_ratio = mean(keep[, 2]) / inp[2], Omega_ratio_se = bm[2] / inp[2])
}
res <- do.call(rbind, mclapply(seq_len(nrow(grid)), one, mc.cores = cores, mc.set.seed = FALSE))
saveRDS(res, here("analysis/sa1/mcem/em_map_grid.rds"))
print(format(res, digits = 3), row.names = FALSE)
