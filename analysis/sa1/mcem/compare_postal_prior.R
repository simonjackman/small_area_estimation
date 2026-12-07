# Sensitivity of the reported fit (linear_booth, flat priors on venue offsets) to an
# informative prior on the postal LP-vs-Teal offset.
#
# Compares posterior summaries of the postal offsets, the variance components and the
# 95% interval widths of realised SA1 shares (formal vote, SA1s with turnout > 20).
#
# Run:  Rscript analysis/sa1/mcem/compare_postal_prior.R [tag ...]
#       tags default to _postal10 _postal02 (chains written by run_gibbs_real.R)

suppressMessages(library(here))
args <- commandArgs(trailingOnly = TRUE)
tags <- if (length(args)) args else c("_postal10", "_postal02")
dir  <- here("analysis/sa1/mcem/gibbs_real")

fits <- c(list(flat = file.path(dir, "booth60k", sprintf("linear_booth_chain%d.rds", 1:4))),
          setNames(lapply(tags, function(tg) file.path(dir, sprintf("linear_booth%s_chain%d.rds", tg, 1:4))),
                   sub("^_", "", tags)))

# split-free Rhat across chains (rows = draws, columns = chains)
rhat <- function(x) {
  n <- nrow(x); W <- mean(apply(x, 2, var)); B <- n * var(colMeans(x))
  sqrt(((n - 1) / n * W + B / n) / W)
}
rms <- function(a) sqrt(apply(a, 1, function(m) mean(diag(m))))

summarise_fit <- function(files) {
  files <- files[file.exists(files)]
  if (!length(files)) return(NULL)
  ch <- lapply(files, readRDS)
  n  <- min(vapply(ch, function(x) dim(x$realised)[1], 1L))
  ch <- lapply(ch, function(x) { x$keep <- seq_len(n); x })
  parties <- ch[[1]]$parties; formal <- setdiff(parties, "INF")
  n_k <- ch[[1]]$n_k

  # realised shares of the formal vote, draws pooled over chains
  R <- do.call(rbind, lapply(ch, function(x) {
    r <- x$realised[x$keep, , formal, drop = FALSE]
    matrix(r / as.vector(apply(r, c(1, 2), sum)), nrow = dim(r)[1])
  }))
  dim(R) <- c(nrow(R), length(n_k), length(formal))
  q  <- apply(R, c(2, 3), quantile, c(0.025, 0.975), na.rm = TRUE)
  w  <- 100 * (q[2, , ] - q[1, , ]); colnames(w) <- formal
  mn <- 100 * apply(R, c(2, 3), mean, na.rm = TRUE); colnames(mn) <- formal

  scal <- function(f) sapply(ch, function(x) f(x)[x$keep])
  sm   <- function(m) c(mean = mean(m), lo = quantile(m, 0.025, names = FALSE),
                        hi = quantile(m, 0.975, names = FALSE), rhat = rhat(m))
  pm1 <- parties[-length(parties)]
  postal <- t(sapply(seq_along(pm1), function(p) sm(scal(function(x) x$Delta[, p, 3]))))
  rownames(postal) <- pm1
  vc <- rbind(Sigma = sm(scal(function(x) rms(x$Sigma))), Omega = sm(scal(function(x) rms(x$Omega))),
              Tau   = sm(scal(function(x) rms(x$Tau))))
  list(n_chains = length(ch), n_draws = n, width = w, mean = mn, keep = n_k > 20, postal = postal, vc = vc,
       prior = ch[[1]]$prior[c("delta_mean", "delta_sd")])
}

res <- Filter(Negate(is.null), lapply(fits, summarise_fit))
saveRDS(res, here("analysis/sa1/mcem/gibbs_real_postal_prior_summary.rds"))

show <- c("Teal", "LP", "ALP", "GRN")
cat("\nChains and retained draws per chain\n")
print(sapply(res, function(r) c(chains = r$n_chains, draws = r$n_draws)))
cat("\nPostal offsets, log-odds relative to Teal (mean, 95% interval, Rhat)\n")
for (nm in names(res)) { cat(nm, "\n"); print(round(res[[nm]]$postal, 2)) }
cat("\nRMS SD of the variance components\n")
for (nm in names(res)) { cat(nm, "\n"); print(round(res[[nm]]$vc, 2)) }
cat("\nMedian 95% interval width, realised SA1 share of the formal vote (points), turnout > 20\n")
print(round(sapply(res, function(r) apply(r$width[r$keep, show], 2, median)), 1))
if (length(res) > 1) {
  f <- res$flat
  cat("\nAgainst the flat-prior fit, across SA1s with turnout > 20\n")
  for (nm in setdiff(names(res), "flat")) {
    r <- res[[nm]]
    cat(nm, "\n")
    print(round(rbind(
      `median ratio of widths`       = apply(r$width[f$keep, show] / f$width[f$keep, show], 2, median),
      `5% ratio of widths`           = apply(r$width[f$keep, show] / f$width[f$keep, show], 2, quantile, 0.05),
      `95% ratio of widths`          = apply(r$width[f$keep, show] / f$width[f$keep, show], 2, quantile, 0.95),
      `mean change in mean (points)` = colMeans(r$mean[f$keep, show] - f$mean[f$keep, show]),
      `max |change in mean|`         = apply(abs(r$mean[f$keep, show] - f$mean[f$keep, show]), 2, max)), 2))
  }
}
