# Does the MCEM recover the variance components it is given?
#
# Simulate polling place counts from the model with KNOWN Sigma (SA1 level) and Omega
# (cell level), refit the MCEM, and compare the estimated variance components and the
# SA1 shares with the truth. The mean surface and venue offsets are those of the
# current fit (mcem_fit.RData).
#
# Run:  Rscript analysis/sa1/mcem/check_sigma_recovery.R [n_cores]

suppressMessages({
  library(here); library(tidyverse); library(nnet); library(MASS)
  library(parallel); library(abind); library(randomForestSRC)
})

args    <- commandArgs(trailingOnly = TRUE)
n_cores <- if (length(args) >= 1) as.integer(args[1]) else 3L
out_file <- here("analysis/sa1/mcem/sigma_recovery.rds")

source(here("analysis/sa1/mcem/fit_rf_mstep.R"))
so_path <- here("analysis/sa1/SamplingTables/burnside_contingency.so")
dyn.load(so_path)
for (ex in parse(here("analysis/sa1/mcem/mcem_sa1.R"))) {
  if (is.call(ex) && identical(ex[[1]], as.name("<-")) &&
      is.call(ex[[3]]) && identical(ex[[3]][[1]], as.name("function"))) {
    eval(ex, envir = globalenv())
  }
}

bundle <- readRDS(here("analysis/sa1/model_data_bundle.rds"))
load(here("analysis/sa1/mcem/mcem_fit.RData"))
A_raw <- bundle$A_raw
parties <- c(setdiff(colnames(bundle$V_counts), "Teal"), "Teal")
Z <- bundle$Z_with_intercept
venue_type <- bundle$venue_type
n_k <- colSums(A_raw); K <- ncol(A_raw); P <- length(parties); Pm1 <- P - 1L
pairs <- which(A_raw > 0, arr.ind = TRUE)

# Complete synthetic election; returns the latent quantities as well as the booth counts
simulate_truth <- function(Sigma, Omega) {
  eta_k  <- fit$Eta_k + matrix(rnorm(K * Pm1), K, Pm1) %*% chol(Sigma)
  eta_jk <- eta_k[pairs[, 2], ] + t(fit$Delta[, venue_type[pairs[, 1]]]) +
    matrix(rnorm(nrow(pairs) * Pm1), nrow(pairs), Pm1) %*% chol(Omega)
  theta_jk <- softmax_rows(eta_jk)
  y_jk <- t(vapply(seq_len(nrow(pairs)),
                   \(n) as.numeric(rmultinom(1, A_raw[pairs[n, , drop = FALSE]], theta_jk[n, ])),
                   numeric(P)))
  V <- rowsum(y_jk, pairs[, 1]); dimnames(V) <- list(rownames(A_raw), parties)
  list(V = V, eta_k = eta_k, share_k = rowsum(y_jk, pairs[, 2]) / n_k,
       Sigma_realised = cov.wt(eta_k - fit$Eta_k, wt = n_k, method = "ML")$cov)
}

scenarios <- list(
  list(label = "Sigma as fitted, Omega as fitted", s = 1,  o = 1),
  list(label = "Sigma SD x5, Omega as fitted",     s = 5,  o = 1),
  list(label = "Sigma SD x10, Omega as fitted",    s = 10, o = 1),
  list(label = "Sigma SD x5, Omega SD x3",         s = 5,  o = 3)
)
M_schedule <- c(rep(10L, 10), rep(50L, 10), rep(200L, 15))
rf_params  <- list(mtry_vals = 2L, nodesize_vals = 20L, nsplit_vals = 0L, ntree = 500L)
cl_rf <- parallel::makeCluster(2L)
invisible(parallel::clusterEvalQ(cl_rf, library(randomForestSRC)))

results <- list()
for (i in seq_along(scenarios)) {
  sc <- scenarios[[i]]
  set.seed(5120L + i)
  Sigma_true <- sc$s^2 * fit$sigma
  Omega_true <- sc$o^2 * fit$omega
  truth <- simulate_truth(Sigma_true, Omega_true)
  t0 <- Sys.time()
  invisible(capture.output(
    fit_s <- tryCatch(
      mcem_sa1(A_raw, truth$V, Z, venue_type, n_venue_types = length(unique(venue_type)),
               M_schedule = M_schedule, n_cores = n_cores, verbose = FALSE,
               use_mrf = TRUE, rf_cl = cl_rf, rf_params = rf_params),
      error = function(e) e)
  ))
  secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  if (inherits(fit_s, "error")) {
    cat(sprintf("%s  scenario %d FAILED: %s\n", format(Sys.time(), "%H:%M:%S"), i, conditionMessage(fit_s)))
    next
  }
  results[[i]] <- list(
    label = sc$label, Sigma_true = Sigma_true, Omega_true = Omega_true,
    Sigma_realised = truth$Sigma_realised, Sigma_hat = fit_s$sigma, Omega_hat = fit_s$omega,
    sigma_path = t(vapply(fit_s$history, \(h) diag(h$sigma), numeric(Pm1))),
    omega_path = t(vapply(fit_s$history, \(h) diag(h$omega), numeric(Pm1))),
    theta_true = softmax_rows(truth$eta_k), share_true = truth$share_k,
    Eta_hat = fit_s$Eta_k, Theta_hat = fit_s$Theta_k, seconds = secs
  )
  saveRDS(list(results = results, parties = parties, n_k = n_k), out_file)
  cat(sprintf("%s  scenario %d (%s) done in %.0f s: mean SD true %.2f, estimated %.2f\n",
              format(Sys.time(), "%H:%M:%S"), i, sc$label, secs,
              mean(sqrt(diag(Sigma_true))), mean(sqrt(diag(fit_s$sigma)))))
}
