# Variant fits of gibbs_sa1() on the real Wentworth data, one chain per process.
# A separate driver from run_gibbs_real.R so that script is not edited while chains run.
#
# Run:  Rscript analysis/sa1/mcem/run_gibbs_variant.R tag chain surface booth prior_sd covset [n_iter n_warmup thin]
#   surface  linear | linspatialpen (linear + penalised thin-plate spline in SA1 centroids)
#   booth    1 = polling place effects, 0 = none
#   prior_sd prior SD for Sigma and Omega (prior mean sd^2 * I)
#   covset   base   = the four model covariates
#            rent   = base + renter share, flat prior
#            ext    = base + six further Census covariates, flat priors
#            extpen = as ext, with the shrinkage prior on the six extra coefficients
# Output: analysis/sa1/mcem/gibbs_real/overnight/<tag>_chain<chain>.rds

suppressMessages(library(here))
source(here("analysis/sa1/mcem/gibbs_sa1.R")); gs_load_so()
a <- commandArgs(trailingOnly = TRUE)
tag <- a[1]; chain <- as.integer(a[2]); surface <- a[3]; booth <- a[4] == "1"
prior_sd <- as.numeric(a[5]); covset <- a[6]
n_iter   <- if (length(a) >= 7) as.integer(a[7]) else 60000L
n_warmup <- if (length(a) >= 8) as.integer(a[8]) else 10000L
thin     <- if (length(a) >= 9) as.integer(a[9]) else 20L
out_dir <- here("analysis/sa1/mcem/gibbs_real/overnight"); dir.create(out_dir, showWarnings = FALSE)

b <- readRDS(here("analysis/sa1/model_data_bundle.rds"))
parties <- c(setdiff(colnames(b$V_counts), "Teal"), "Teal")
Z <- b$Z_with_intercept; pen <- integer(0)

extra_vars <- c("sa1_rent", "sa1_no_religion", "university", "Median_tot_hhd_inc_weekly_G02",
                "Average_household_size_G02", "Median_rent_weekly_G02")
# "rent": the four model covariates plus renter share only
if (covset == "rent") extra_vars <- "sa1_rent"
# "swap": renter share replaces Indigenous share (Jewish, professional, median age, renter share)
if (covset == "swap") { extra_vars <- "sa1_rent"; Z <- Z[, colnames(Z) != "sa1_indigenous"] }
if (covset %in% c("ext", "extpen", "rent", "swap")) {
  cv <- fst::read_fst(here("common_data/Census/2021/SA1/sa1_all_covariates.fst"))
  w  <- cv[match(b$sa1_ids, cv$SA1), ]
  w$university <- w$sa1_Bachelor_Degree + w$sa1_Postgrad_Degree + w$sa1_Grad_Diploma_or_Grad_Cert
  # zero medians and averages are Census artefacts (SA1s with no usual residents)
  for (v in grep("^Median|^Average", names(w), value = TRUE)) w[[v]][w[[v]] == 0] <- NA
  X <- sapply(w[extra_vars], function(x) { x[is.na(x)] <- median(x, na.rm = TRUE); as.numeric(scale(x)) })
  Z <- cbind(Z, X)
  if (covset == "extpen") pen <- match(extra_vars, colnames(Z))
}
if (surface == "linspatialpen") {
  shp <- sf::st_read(here("data/2025/wentworth/sa1_wentworth_shp.json"), quiet = TRUE)
  xy  <- suppressWarnings(sf::st_coordinates(sf::st_centroid(sf::st_geometry(shp))))[match(b$sa1_ids, shp$SA1), ]
  d   <- data.frame(x = scale(xy[, 1])[, 1], y = scale(xy[, 2])[, 1])
  S   <- scale(mgcv::smoothCon(mgcv::s(x, y, k = 10), data = d, absorb.cons = TRUE)[[1]]$X)
  colnames(S) <- paste0("spatial", seq_len(ncol(S)))
  Z <- cbind(Z, S); pen <- c(pen, grep("^spatial", colnames(Z)))
}
stopifnot(!anyNA(Z), qr(Z)$rank == ncol(Z))
dat <- gs_data(b$A_raw, b$V_counts[, parties], Z, b$venue_type)
if (length(pen)) dat$pen <- pen
# GS_BFREE=ppvc: polling place effects at the PPVCs only (venue type 2)
if (Sys.getenv("GS_BFREE") == "ppvc") { dat$bfree <- which(b$venue_type == 2L); stopifnot(length(dat$bfree) == 10L) }
cat(sprintf("%s  %s chain %d: surface %s, booth %s, prior SD %.3f, covset %s, %d columns (%d penalised), %d sweeps\n",
            format(Sys.time(), "%H:%M:%S"), tag, chain, surface, booth, prior_sd, covset, ncol(Z), length(pen), n_iter))

set.seed(sum(utf8ToInt(tag)) * 7L + c(1873L, 5526L, 2947L, 8061L)[chain])
t0 <- Sys.time()
f <- gibbs_sa1(dat, n_iter = n_iter, n_warmup = n_warmup, thin = thin,
               prior = list(nu0 = NULL, sd_sigma = prior_sd, sd_omega = prior_sd),
               init_scale = c(0.3, 1, 2, 4)[chain], booth_effect = booth, verbose = n_iter %/% 6L)
q <- function(x) list(mean = apply(x, c(2, 3), mean), lo = apply(x, c(2, 3), quantile, 0.025),
                      hi = apply(x, c(2, 3), quantile, 0.975))
saveRDS(list(
  tag = tag, chain = chain, surface = surface, booth = booth, prior_sd = prior_sd, covset = covset,
  n_iter = n_iter, n_warmup = n_warmup, thin = thin, design_cols = colnames(Z), pen = pen,
  parties = parties, n_k = dat$n_k, seconds = as.numeric(difftime(Sys.time(), t0, units = "secs")),
  realised = f$realised, latent = q(f$latent), g_mean = Z %*% apply(f$B, c(2, 3), mean),
  Sigma = f$Sigma, Omega = f$Omega, Tau = f$Tau, Delta = f$Delta, B = f$B,
  b_mean = if (!is.null(f$b)) apply(f$b, c(2, 3), mean), b_sd = if (!is.null(f$b)) apply(f$b, c(2, 3), sd), bfree = dat$bfree,
  lambda = f$lambda[seq(n_warmup + thin, n_iter, by = thin)], trace = f$trace, accept = f$accept
), file.path(out_dir, sprintf("%s_chain%d.rds", tag, chain)))
cat(format(Sys.time(), "%H:%M:%S"), "done\n")
