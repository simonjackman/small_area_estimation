# Recovery simulation for the penalised spatial surface under the reported covariates
# (Jewish, professional, median age, renter share), with replicates.
#
# Scenarios (each simulates from a model fitted to the real data, at its posterior means):
#   spatial   : truth = reported model + penalised spatial surface (chains swap_spatialpen)
#   nospatial : truth = reported model (chains swap)
# Each simulated election is fitted with the reported model ("base") and with the penalised
# spatial surface added ("pen"). One process per (scenario, replicate, fit, chain).
#
# Run:  Rscript analysis/sa1/mcem/check_spatial_recovery_reported.R scenario rep fit chain [n_iter] [n_warmup]

suppressMessages(library(here))
source(here("analysis/sa1/mcem/gibbs_sa1.R")); gs_load_so()
a <- commandArgs(trailingOnly = TRUE)
scenario <- a[1]; rep_id <- as.integer(a[2]); fit_type <- a[3]; chain <- as.integer(a[4])
n_iter   <- if (length(a) >= 5) as.integer(a[5]) else 40000L
n_warmup <- if (length(a) >= 6) as.integer(a[6]) else 10000L
thin <- 20L
o <- here("analysis/sa1/mcem/gibbs_real/overnight")
out_dir <- here("analysis/sa1/mcem/gibbs_real/recovery_spatial_reported"); dir.create(out_dir, showWarnings = FALSE)

bun <- readRDS(here("analysis/sa1/model_data_bundle_reported.rds"))
b0  <- readRDS(here("analysis/sa1/model_data_bundle.rds"))
parties <- c(setdiff(colnames(b0$V_counts), "Teal"), "Teal")
Zb <- bun$Z_with_intercept
shp <- sf::st_read(here("data/2025/wentworth/sa1_wentworth_shp.json"), quiet = TRUE)
xy  <- suppressWarnings(sf::st_coordinates(sf::st_centroid(sf::st_geometry(shp))))[match(b0$sa1_ids, shp$SA1), ]
d   <- data.frame(x = scale(xy[, 1])[, 1], y = scale(xy[, 2])[, 1])
S   <- scale(mgcv::smoothCon(mgcv::s(x, y, k = 10), data = d, absorb.cons = TRUE)[[1]]$X)
colnames(S) <- paste0("spatial", seq_len(ncol(S)))
Zs <- cbind(Zb, S); sp <- grep("^spatial", colnames(Zs))

# truth: posterior means of the corresponding real-data fit
tag <- if (scenario == "spatial") "swap_spatialpen" else "swap"
ch  <- lapply(1:4, function(c) readRDS(file.path(o, sprintf("%s_chain%d.rds", tag, c))))
Zt  <- if (scenario == "spatial") Zs else Zb
stopifnot(identical(unname(ch[[1]]$design_cols[-1]), unname(colnames(Zt)[-1])))
pm <- function(nm) Reduce(`+`, lapply(ch, function(x) apply(x[[nm]], c(2, 3), mean))) / length(ch)
B <- pm("B"); Delta <- pm("Delta"); Sigma <- pm("Sigma"); Omega <- pm("Omega"); Tau <- pm("Tau")
stopifnot(max(abs(Zt %*% B - Reduce(`+`, lapply(ch, `[[`, "g_mean")) / 4)) < 1e-6)
rm(ch)

dat0 <- gs_data(b0$A_raw, b0$V_counts[, parties], Zt, b0$venue_type)
K <- dat0$K; P <- dat0$P; Pm1 <- P - 1L
set.seed(20000L + 1000L * (scenario == "spatial") + rep_id)   # same election for every fit of a replicate
g_true <- Zt %*% B
eta_k  <- g_true + matrix(rnorm(K * Pm1), K, Pm1) %*% chol(Sigma)
bj <- matrix(0, dat0$J, Pm1)
bj[dat0$bfree, ] <- matrix(rnorm(length(dat0$bfree) * Pm1), ncol = Pm1) %*% chol(Tau)
eta_jk <- eta_k[dat0$ck, ] + t(Delta)[dat0$cv, ] + bj[dat0$cj, ] +
  matrix(rnorm(dat0$N * Pm1), dat0$N, Pm1) %*% chol(Omega)
th <- gs_softmax(eta_jk)
y  <- t(vapply(seq_len(dat0$N), function(n) as.numeric(rmultinom(1, dat0$cn[n], th[n, ])), numeric(P)))
V  <- rowsum(y, dat0$cj); dimnames(V) <- list(rownames(b0$A_raw), parties)
share_true <- rowsum(y, dat0$ck) / dat0$n_k

Z   <- if (fit_type == "pen") Zs else Zb
dat <- gs_data(b0$A_raw, V, Z, b0$venue_type)
if (fit_type == "pen") dat$pen <- sp
set.seed(c(4671L, 9203L)[chain] + (fit_type == "pen") * 13L + (scenario == "spatial") * 101L + 7L * rep_id)
f <- gibbs_sa1(dat, n_iter = n_iter, n_warmup = n_warmup, thin = thin, booth_effect = TRUE,
               init_scale = c(0.5, 2)[chain], verbose = n_iter %/% 4L)
rms <- function(A) apply(A, 1, function(M) sqrt(mean(diag(M))))
saveRDS(list(
  scenario = scenario, rep = rep_id, fit = fit_type, chain = chain, parties = parties, n_k = dat$n_k,
  truth = list(share = share_true, sigma = sqrt(mean(diag(Sigma))), omega = sqrt(mean(diag(Omega))),
               tau = sqrt(mean(diag(Tau)))),
  realised = f$realised, sigma = rms(f$Sigma), omega = rms(f$Omega), tau = rms(f$Tau)
), file.path(out_dir, sprintf("%s_r%d_%s_chain%d.rds", scenario, rep_id, fit_type, chain)))
cat(format(Sys.time(), "%H:%M:%S"), "done\n")
