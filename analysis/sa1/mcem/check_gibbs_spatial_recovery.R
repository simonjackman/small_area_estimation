# Recovery check for the penalised spatial surface (surface "linspatialpen_booth").
#
# Elections are simulated from the model at the posterior means of the real-data
# penalised spatial fit (coefficients, venue offsets, Sigma, Omega, Tau), with fresh
# SA1, booth and cell effects. Two scenarios:
#   spatial   : the true surface includes the fitted spatial component
#   nospatial : the spatial coefficients are set to zero (does the extra flexibility hurt?)
# Each simulated election is fitted with the booth-only model ("linear") and with the
# penalised spatial model ("pen"). One process per (scenario, fit, chain).
#
# Run:  Rscript analysis/sa1/mcem/check_gibbs_spatial_recovery.R scenario fit chain [n_iter] [n_warmup]

suppressMessages(library(here))
source(here("analysis/sa1/mcem/gibbs_sa1.R")); gs_load_so()
args <- commandArgs(trailingOnly = TRUE)
scenario <- args[1]; fit_type <- args[2]; chain <- as.integer(args[3])
n_iter   <- if (length(args) >= 4) as.integer(args[4]) else 40000L
n_warmup <- if (length(args) >= 5) as.integer(args[5]) else 10000L
out_dir <- here("analysis/sa1/mcem/gibbs_real/recovery_spatial")
dir.create(out_dir, showWarnings = FALSE)

# gs_design() lives in run_gibbs_real.R, which runs a fit when sourced
for (ex in parse(here("analysis/sa1/mcem/run_gibbs_real.R")))
  if (is.call(ex) && identical(ex[[1]], as.name("<-")) && identical(ex[[2]], as.name("gs_design"))) eval(ex)

b <- readRDS(here("analysis/sa1/model_data_bundle.rds"))
parties <- c(setdiff(colnames(b$V_counts), "Teal"), "Teal")
Zs <- gs_design(b$Z_with_intercept, "linspatial", sa1_ids = b$sa1_ids)
sp <- grep("^spatial", colnames(Zs))

# truth: posterior means of the real-data penalised spatial fit
ch <- lapply(1:4, function(c) readRDS(here(sprintf("analysis/sa1/mcem/gibbs_real/linspatialpen_booth_chain%d.rds", c))))
pm <- function(nm) Reduce(`+`, lapply(ch, function(x) apply(x[[nm]], c(2, 3), mean))) / length(ch)
B <- pm("B"); Delta <- pm("Delta"); Sigma <- pm("Sigma"); Omega <- pm("Omega"); Tau <- pm("Tau")
rm(ch)
if (scenario == "nospatial") B[sp, ] <- 0

dat0 <- gs_data(b$A_raw, b$V_counts[, parties], Zs, b$venue_type)
K <- dat0$K; P <- dat0$P; Pm1 <- P - 1L
set.seed(if (scenario == "spatial") 3158L else 7426L)        # same election for every fit of a scenario
g_true <- Zs %*% B
eta_k  <- g_true + matrix(rnorm(K * Pm1), K, Pm1) %*% chol(Sigma)
bj <- matrix(0, dat0$J, Pm1)
bj[dat0$bfree, ] <- matrix(rnorm(length(dat0$bfree) * Pm1), ncol = Pm1) %*% chol(Tau)
eta_jk <- eta_k[dat0$ck, ] + t(Delta)[dat0$cv, ] + bj[dat0$cj, ] +
  matrix(rnorm(dat0$N * Pm1), dat0$N, Pm1) %*% chol(Omega)
th <- gs_softmax(eta_jk)
y  <- t(vapply(seq_len(dat0$N), function(n) as.numeric(rmultinom(1, dat0$cn[n], th[n, ])), numeric(P)))
V  <- rowsum(y, dat0$cj); dimnames(V) <- list(rownames(b$A_raw), parties)
share_true <- rowsum(y, dat0$ck) / dat0$n_k

Z   <- if (fit_type == "pen") Zs else b$Z_with_intercept
dat <- gs_data(b$A_raw, V, Z, b$venue_type)
if (fit_type == "pen") dat$pen <- sp
set.seed(c(4671L, 9203L)[chain] + (fit_type == "pen") * 13L + (scenario == "spatial") * 101L)
f <- gibbs_sa1(dat, n_iter = n_iter, n_warmup = n_warmup, thin = 20L, booth_effect = TRUE,
               init_scale = c(0.5, 2)[chain], verbose = n_iter %/% 8L)

keep <- seq(n_warmup + 20L, n_iter, by = 20L)
saveRDS(list(
  scenario = scenario, fit = fit_type, chain = chain, parties = parties, n_k = dat$n_k,
  truth = list(Sigma = Sigma, Omega = Omega, Tau = Tau, g = g_true, share = share_true, b = bj,
               sp_rms = sqrt(mean(B[sp, ]^2))),
  realised = f$realised, Sigma = f$Sigma, Omega = f$Omega, Tau = f$Tau,
  g_mean = Z %*% apply(f$B, c(2, 3), mean), b_mean = apply(f$b, c(2, 3), mean),
  lambda = f$lambda[keep], trace = f$trace
), file.path(out_dir, sprintf("%s_%s_chain%d.rds", scenario, fit_type, chain)))
cat(format(Sys.time(), "%H:%M:%S"), "done\n")
