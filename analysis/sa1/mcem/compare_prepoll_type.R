# Compare the reported fit (linear_booth; declaration pre-poll grouped with election-day
# polling places) with the fit that gives declaration pre-poll its own type
# (run_gibbs_prepoll.R). Widths are 95% intervals for realised SA1 shares of the formal
# vote, SA1s with turnout > 20, as in compare_postal_prior.R.
#
# Run:  Rscript analysis/sa1/mcem/compare_prepoll_type.R

suppressMessages(library(here))
dir  <- here("analysis/sa1/mcem/gibbs_real")
fits <- list(reported = file.path(dir, "booth60k", sprintf("linear_booth_chain%d.rds", 1:4)),
             prepoll  = file.path(dir, sprintf("linear_booth_prepoll_chain%d.rds", 1:4)))
show <- c("Teal", "LP", "ALP", "GRN")

rhat <- function(x) {
  n <- nrow(x); W <- mean(apply(x, 2, var)); B <- n * var(colMeans(x))
  sqrt(((n - 1) / n * W + B / n) / W)
}
rms <- function(a) sqrt(apply(a, 1, function(m) mean(diag(m))))
sm  <- function(m) c(mean = mean(m), lo = quantile(m, 0.025, names = FALSE),
                     hi = quantile(m, 0.975, names = FALSE), rhat = rhat(m))

summarise_fit <- function(files) {
  files <- files[file.exists(files)]
  if (!length(files)) return(NULL)
  ch <- lapply(files, readRDS)
  n  <- min(vapply(ch, function(x) dim(x$realised)[1], 1L))
  parties <- ch[[1]]$parties; formal <- setdiff(parties, "INF"); pm1 <- parties[-length(parties)]
  n_k <- ch[[1]]$n_k; keep <- n_k > 20

  shares <- function(x) {
    r <- x$realised[seq_len(n), , formal, drop = FALSE]
    array(r / as.vector(apply(r, c(1, 2), sum)), dim(r), list(NULL, NULL, formal))
  }
  stats <- function(R) {
    q <- apply(R, c(2, 3), quantile, c(0.025, 0.975), na.rm = TRUE)
    list(width = 100 * (q[2, , ] - q[1, , ]), mean = 100 * apply(R, c(2, 3), mean, na.rm = TRUE))
  }
  per_chain <- lapply(ch, function(x) stats(shares(x)))
  pooled <- stats(do.call(abind1, lapply(ch, shares)))

  scal <- function(f) sapply(ch, function(x) f(x)[seq_len(n)])
  nv <- dim(ch[[1]]$Delta)[3]
  delta <- lapply(setNames(2:nv, c("ppvc", "postal", "absent", "prepoll")[seq_len(nv - 1)]), function(v) {
    d <- t(sapply(seq_along(pm1), function(p) sm(scal(function(x) x$Delta[, p, v])))); rownames(d) <- pm1; d
  })
  list(n_chains = length(ch), n_draws = n, keep = keep, width = pooled$width, mean = pooled$mean,
       median_width = apply(pooled$width[keep, show], 2, median),
       chain_median_width = sapply(per_chain, function(s) apply(s$width[keep, show], 2, median)),
       vc = rbind(Sigma = sm(scal(function(x) rms(x$Sigma))), Omega = sm(scal(function(x) rms(x$Omega))),
                  Tau = sm(scal(function(x) rms(x$Tau)))),
       delta = delta)
}
# bind arrays along the first (draws) dimension
abind1 <- function(...) {
  a <- list(...); d <- dim(a[[1]])
  out <- do.call(rbind, lapply(a, function(x) matrix(x, nrow = dim(x)[1])))
  array(out, c(nrow(out), d[-1]), c(list(NULL), dimnames(a[[1]])[-1]))
}

res <- Filter(Negate(is.null), lapply(fits, summarise_fit))
saveRDS(res, here("analysis/sa1/mcem/gibbs_real_prepoll_summary.rds"))

for (nm in names(res)) {
  r <- res[[nm]]
  cat(sprintf("\n==== %s: %d chains, %d draws per chain ====\n", nm, r$n_chains, r$n_draws))
  cat("RMS SD of the variance components (mean, 95% interval, Rhat)\n"); print(round(r$vc, 2))
  cat("Median 95% interval width (points), pooled, then by chain\n")
  print(round(cbind(pooled = r$median_width, r$chain_median_width), 1))
  cat("Offsets by type, log-odds relative to Teal\n")
  for (v in names(r$delta)) { cat(v, "\n"); print(round(r$delta[[v]], 2)) }
}
if (length(res) == 2) {
  a <- res$reported; p <- res$prepoll
  cat("\n==== pre-poll as own type against the reported fit, SA1s with turnout > 20 ====\n")
  print(round(rbind(
    `median ratio of widths`       = apply(p$width[a$keep, show] / a$width[a$keep, show], 2, median),
    `mean change in mean (points)` = colMeans(p$mean[a$keep, show] - a$mean[a$keep, show]),
    `max |change in mean|`         = apply(abs(p$mean[a$keep, show] - a$mean[a$keep, show]), 2, max)), 2))
}
