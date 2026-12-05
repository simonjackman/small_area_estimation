# Fit gibbs_sa1() to the real Wentworth data, one chain per process.
#
# surface = "linear": intercept + 4 standardised covariates
# surface = "linspatial": linear plus a smooth function of SA1 centroid coordinates (9 columns)
# surface = "spline": intercept + natural cubic spline (up to 2 interior knots at the
#                     terciles) of each covariate, columns standardised
#
# Chains start from different scales of Sigma and Omega so that agreement across
# chains is informative about convergence.
#
# Run:  Rscript analysis/sa1/mcem/run_gibbs_real.R surface chain [n_iter] [n_warmup] [thin]

suppressMessages(library(here))
source(here("analysis/sa1/mcem/gibbs_sa1.R"))
gs_load_so()

args     <- commandArgs(trailingOnly = TRUE)
surface  <- args[1]
chain    <- as.integer(args[2])
n_iter   <- if (length(args) >= 3) as.integer(args[3]) else 20000L
n_warmup <- if (length(args) >= 4) as.integer(args[4]) else 5000L
thin     <- if (length(args) >= 5) as.integer(args[5]) else 10L
tag      <- if (length(args) >= 6) args[6] else ""      # suffix for the output file, e.g. "_long"
# optional normal prior on the postal LP-vs-Teal offset, as "mean,sd" (e.g. "0.15,0.10");
# every other venue offset keeps its flat prior
postal_lp <- if (length(args) >= 7) as.numeric(strsplit(args[7], ",")[[1]]) else NULL
out_dir  <- here("analysis/sa1/mcem/gibbs_real")
dir.create(out_dir, showWarnings = FALSE)

gs_design <- function(Z, surface, sa1_ids = b$sa1_ids) {
  if (surface == "linear") return(Z)
  if (surface == "linspatial") {
    # linear covariates plus a thin-plate regression spline in the SA1 centroid coordinates
    shp <- sf::st_read(here("data/2025/wentworth/sa1_wentworth_shp.json"), quiet = TRUE)
    xy  <- suppressWarnings(sf::st_coordinates(sf::st_centroid(sf::st_geometry(shp))))[match(sa1_ids, shp$SA1), ]
    d   <- data.frame(x = scale(xy[, 1])[, 1], y = scale(xy[, 2])[, 1])
    S   <- mgcv::smoothCon(mgcv::s(x, y, k = 10), data = d, absorb.cons = TRUE)[[1]]$X
    colnames(S) <- paste0("spatial", seq_len(ncol(S)))
    Zs <- cbind(Z, scale(S))
    stopifnot(!anyNA(Zs), qr(Zs)$rank == ncol(Zs))
    return(Zs)
  }
  X <- Z[, -1, drop = FALSE]
  S <- do.call(cbind, lapply(seq_len(ncol(X)), function(j) {
    x  <- X[, j]
    # skewed covariates can have terciles tied with the minimum; keep distinct interior knots only
    kn <- unique(quantile(x, c(1 / 3, 2 / 3)))
    kn <- kn[kn > min(x) & kn < max(x)]
    s  <- splines::ns(x, knots = kn)
    colnames(s) <- paste0(colnames(X)[j], "_ns", seq_len(ncol(s)))
    s
  }))
  Zs <- cbind(intercept = 1, scale(S))
  stopifnot(qr(Zs)$rank == ncol(Zs))
  Zs
}

b <- readRDS(here("analysis/sa1/model_data_bundle.rds"))
parties <- c(setdiff(colnames(b$V_counts), "Teal"), "Teal")
booth <- grepl("_booth$", surface)          # e.g. "linear_booth": add booth random effects
base  <- sub("_booth$", "", surface)
# "linspatialpen": the linspatial design with a shrinkage prior on the spatial coefficients
Z   <- gs_design(b$Z_with_intercept, sub("pen$", "", base))
dat <- gs_data(b$A_raw, b$V_counts[, parties], Z, b$venue_type)
if (grepl("pen$", base)) dat$pen <- grep("^spatial", colnames(Z))
cat(sprintf("%s  surface = %s (%d columns, condition number %.0f), chain %d, %d sweeps\n",
            format(Sys.time(), "%H:%M:%S"), surface, ncol(Z), kappa(crossprod(Z), exact = TRUE), chain, n_iter))

# prior SD for Sigma and Omega (prior mean sd^2 * I); set GS_PRIOR_SD for sensitivity runs
prior_sd <- as.numeric(Sys.getenv("GS_PRIOR_SD", "0.5"))
prior <- list(nu0 = NULL, sd_sigma = prior_sd, sd_omega = prior_sd)
if (!is.null(postal_lp)) {
  v_postal <- 3L                             # venue types: 1 ordinary, 2 PPVC, 3 postal, 4 absent
  stopifnot(length(postal_lp) == 2, sum(b$venue_type == v_postal) == 1, "LP" %in% parties[-length(parties)])
  prior$delta_mean <- matrix(0, dat$P - 1L, dat$nv)
  prior$delta_sd   <- matrix(Inf, dat$P - 1L, dat$nv)
  prior$delta_mean[match("LP", parties), v_postal] <- postal_lp[1]
  prior$delta_sd[match("LP", parties), v_postal]   <- postal_lp[2]
  cat(sprintf("prior on postal LP offset: N(%.3f, %.3f^2)\n", postal_lp[1], postal_lp[2]))
}

set.seed(c(1873L, 5526L, 2947L, 8061L)[chain] + grepl("^spline", surface) * 17L + booth * 31L)
t0 <- Sys.time()
f  <- gibbs_sa1(dat, n_iter = n_iter, n_warmup = n_warmup, thin = thin, prior = prior,
                init_scale = c(0.3, 1, 2, 4)[chain], booth_effect = booth, verbose = max(1L, n_iter %/% 10L))
secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))

q <- function(a) list(mean = apply(a, c(2, 3), mean), lo = apply(a, c(2, 3), quantile, 0.025),
                      hi = apply(a, c(2, 3), quantile, 0.975))
saveRDS(list(
  surface = surface, chain = chain, n_iter = n_iter, n_warmup = n_warmup, thin = thin,
  seconds = secs, design_cols = colnames(Z), parties = parties, n_k = dat$n_k,
  realised = f$realised, latent = q(f$latent), g_mean = Z %*% apply(f$B, c(2, 3), mean),
  Sigma = f$Sigma, Omega = f$Omega, Delta = f$Delta, B = f$B, Tau = f$Tau, b = f$b, lambda = f$lambda, pen = dat$pen,
  trace = f$trace, accept = f$accept, tune = f$tune, prior = f$prior
), file.path(out_dir, sprintf("%s%s_chain%d.rds", surface, tag, chain)))
cat(sprintf("%s  done in %.0f s\n", format(Sys.time(), "%H:%M:%S"), secs))
