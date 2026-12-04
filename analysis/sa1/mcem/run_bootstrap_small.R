# Small parametric bootstrap of the MCEM fit, to gauge how much parameter-estimation
# uncertainty widens the SA1 intervals relative to the shrinkage-only draws.
#
# Each replicate simulates polling place counts from the fitted model
# (simulate_dataset() in mcem_sa1.R) and refits the full MCEM on a short schedule.
# Results are saved after every replicate, so the run can be inspected or stopped early.
#
# Run:  Rscript analysis/sa1/mcem/run_bootstrap_small.R [n_boot] [n_cores]

suppressMessages({
  library(here); library(tidyverse); library(nnet); library(MASS)
  library(parallel); library(abind); library(randomForestSRC)
})

args    <- commandArgs(trailingOnly = TRUE)
n_boot  <- if (length(args) >= 1) as.integer(args[1]) else 20L
n_cores <- if (length(args) >= 2) as.integer(args[2]) else max(2L, parallel::detectCores() - 2L)
out_file <- here("analysis/sa1/mcem/mcem_bootstrap_small.rds")

source(here("analysis/sa1/mcem/fit_rf_mstep.R"))
so_path <- here("analysis/sa1/SamplingTables/burnside_contingency.so")
dyn.load(so_path)

# Lift function definitions from mcem_sa1.R; sourcing it would run its top-level code
for (ex in parse(here("analysis/sa1/mcem/mcem_sa1.R"))) {
  if (is.call(ex) && identical(ex[[1]], as.name("<-")) &&
      is.call(ex[[3]]) && identical(ex[[3]][[1]], as.name("function"))) {
    eval(ex, envir = globalenv())
  }
}

bundle <- readRDS(here("analysis/sa1/model_data_bundle.rds"))
load(here("analysis/sa1/mcem/mcem_fit.RData"))
A_raw <- bundle$A_raw
# The fit was run with Teal as the last (reference) column
V_counts <- bundle$V_counts
V_counts <- V_counts[, c(setdiff(colnames(V_counts), "Teal"), "Teal")]
Z <- bundle$Z_with_intercept
venue_type <- bundle$venue_type
P <- ncol(V_counts)

M_schedule <- c(rep(10L, 10), rep(50L, 10), rep(200L, 15))
rf_params  <- list(mtry_vals = 2L, nodesize_vals = 20L, nsplit_vals = 0L, ntree = 500L)

draws   <- array(NA_real_, c(n_boot, ncol(A_raw), P),
                 dimnames = list(NULL, colnames(A_raw), colnames(V_counts)))
elapsed <- rep(NA_real_, n_boot)

cl_rf <- parallel::makeCluster(2L)
invisible(parallel::clusterEvalQ(cl_rf, library(randomForestSRC)))

cat(sprintf("%s  bootstrap: %d replicates, %d cores, %d MCEM iterations each\n",
            format(Sys.time(), "%H:%M:%S"), n_boot, n_cores, length(M_schedule)))

for (b in seq_len(n_boot)) {
  set.seed(7300L + b)
  t0 <- Sys.time()
  V_star <- simulate_dataset(fit$Eta_k, fit$Delta, fit$sigma, fit$omega, A_raw, venue_type, P)
  dimnames(V_star) <- dimnames(V_counts)
  # mcem_sa1() prints per-iteration diagnostics; keep the log to one line per replicate
  invisible(capture.output(
    fit_b <- tryCatch(
      mcem_sa1(A_raw, V_star, Z, venue_type, n_venue_types = length(unique(venue_type)),
               M_schedule = M_schedule, n_cores = n_cores, verbose = FALSE,
               use_mrf = TRUE, rf_cl = cl_rf, rf_params = rf_params),
      error = function(e) e)
  ))
  elapsed[b] <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  if (inherits(fit_b, "error")) {
    cat(sprintf("%s  replicate %d FAILED: %s\n", format(Sys.time(), "%H:%M:%S"), b,
                conditionMessage(fit_b)))
  } else {
    draws[b, , ] <- fit_b$Theta_k
    cat(sprintf("%s  replicate %d / %d done in %.0f s\n",
                format(Sys.time(), "%H:%M:%S"), b, n_boot, elapsed[b]))
  }
  saveRDS(list(draws = draws, elapsed = elapsed, M_schedule = M_schedule,
               rf_params = rf_params, n_done = b), out_file)
}
