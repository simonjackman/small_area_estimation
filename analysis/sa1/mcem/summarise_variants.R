# Summaries of variant Gibbs fits (prior profile, spatial without polling place effects,
# extended covariates). gs_summarise() takes the chain files of one fit and returns
#   vc  : posterior summaries of the SDs in Sigma, Omega, Tau (each log-odds vs Teal, and RMS)
#   sa1 : per SA1 and party, posterior mean and 95% interval of the realised share of the formal vote
#   het : per party, SD across SA1s of the posterior means, median interval width, share of SA1s
#         with an interval narrower than uniform sampling, convergence summaries
# Usage: source(here("analysis/sa1/mcem/summarise_variants.R")); s <- gs_summarise(files, "label")

library(dplyr)

gs_uniform_widths <- function() {
  readRDS(here::here("analysis/sa1/mcem/gibbs_real_booth60k_summary.rds")) |>
    select(SA1, party, b_width, b_mean)
}

gs_summarise <- function(files, label, parties4 = c("Teal", "LP", "ALP", "GRN")) {
  ch <- lapply(files, readRDS)
  P <- ch[[1]]$parties; lo <- P[-length(P)]; nk <- ch[[1]]$n_k
  rh <- function(m) if (all(is.finite(m))) posterior::rhat(m) else NA_real_
  sds <- function(x, comp) {                      # draws x (P-1 SDs, RMS)
    d <- t(apply(x[[comp]], 1, function(S) sqrt(diag(S))))
    cbind(d, sqrt(rowMeans(d^2)))
  }
  vc <- bind_rows(lapply(c("Sigma", "Omega", "Tau"), function(comp) {
    if (is.null(ch[[1]][[comp]])) return(NULL)
    a <- simplify2array(lapply(ch, sds, comp = comp))          # draws x 7 x chains
    tibble(component = comp, logodds = c(lo, "RMS"),
           mean = apply(a, 2, mean), lo = apply(a, 2, quantile, 0.025), hi = apply(a, 2, quantile, 0.975),
           rhat = apply(a, 2, rh), ess = apply(a, 2, function(m) posterior::ess_bulk(m)))
  }))
  sa1 <- bind_rows(lapply(parties4, function(p) {
    arr <- simplify2array(lapply(ch, function(x) x$realised[, , p] / (1 - x$realised[, , "INF"])))
    q <- apply(arr, 2, function(v) c(mean(v, na.rm = TRUE), quantile(v, c(0.025, 0.975), na.rm = TRUE)))
    tibble(party = p, SA1 = dimnames(arr)[[2]], n_k = nk, mean = q[1, ], lo = q[2, ], hi = q[3, ],
           width = hi - lo, rhat = apply(arr, 2, rh))
  })) |> left_join(gs_uniform_widths(), by = c("SA1", "party"))
  het <- sa1 |> filter(n_k > 20) |>
    summarise(sd_means = 100 * sd(mean), width = 100 * median(width), uniform = 100 * median(b_width),
              narrower = 100 * mean(width < b_width), rhat_med = median(rhat, na.rm = TRUE),
              rhat_gt1.1 = 100 * mean(rhat > 1.1, na.rm = TRUE), .by = party)
  # computed outside summarise(): `width` there is already the median
  het$narrower <- with(filter(sa1, n_k > 20), tapply(width < b_width, party, mean))[het$party] * 100
  list(label = label, n_chains = length(ch), n_iter = ch[[1]]$n_iter, design_cols = ch[[1]]$design_cols,
       vc = mutate(vc, label = label), sa1 = mutate(sa1, label = label), het = mutate(het, label = label),
       B = if (!is.null(ch[[1]]$B)) {
         a <- do.call(abind::abind, c(lapply(ch, `[[`, "B"), along = 1))
         list(mean = apply(a, c(2, 3), mean), lo = apply(a, c(2, 3), quantile, 0.025), hi = apply(a, c(2, 3), quantile, 0.975))
       },
       lambda = if (!is.null(ch[[1]]$lambda) && length(ch[[1]]$pen)) median(unlist(lapply(ch, `[[`, "lambda"))))
}
