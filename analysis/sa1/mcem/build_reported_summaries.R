# Build every summary file that sa1.qmd and the slides read, for the reported model:
# linear surface in four standardised covariates (Jewish share, professional share, median age,
# renter share), polling place effects, prior SD 0.5 for Sigma and Omega.
#
# Inputs: chains written by run_gibbs_variant.R in gibbs_real/overnight/
#   swap_chain*           reported fit (prior SD 0.5)
#   swap_psd<sd>_chain*   same model under other prior SDs
#   swap_nobooth_chain*   same model without polling place effects
#   rent_psd0.5_chain*, covext_chain*    five- and ten-covariate fits
#   ../booth60k/linear_booth_chain*      earlier fit with Indigenous share in place of renter share
# Outputs (analysis/sa1/mcem/): reported_params.rds, reported_summary.rds, reported_nobooth.rds,
#   reported_prior_profile.rds, reported_prior_sensitivity.rds, reported_surface_decomp.rds,
#   reported_covariate_sensitivity.rds; and analysis/sa1/model_data_bundle_reported.rds
#
# Run:  Rscript analysis/sa1/mcem/build_reported_summaries.R

suppressMessages({ library(here); library(dplyr); library(tidyr) })
m <- here("analysis/sa1/mcem"); o <- file.path(m, "gibbs_real/overnight")
files <- function(tag) sort(Sys.glob(file.path(o, paste0(tag, "_chain[0-9].rds"))))
rh  <- function(x) if (all(is.finite(x))) posterior::rhat(x) else NA_real_
ess <- function(x) if (all(is.finite(x))) posterior::ess_bulk(x) else NA_real_
pp  <- c("Teal", "LP", "ALP", "GRN")

unif <- local({
  load(here("data/2025/wentworth/plotData_burnside.RData"))
  transmute(plotData, SA1, party, b_mean = mean, b_width = hi - lo)
})
prae <- local({
  load(here("data/2025/wentworth/plotData_smh.RData"))
  select(plotData, SA1, party, prae)
})

# per SA1 and party: realised share of the formal vote, pooled over chains
sa1_summary <- function(ch) {
  nk <- ch[[1]]$n_k
  bind_rows(lapply(pp, function(p) {
    arr <- simplify2array(lapply(ch, function(x) x$realised[, , p] / (1 - x$realised[, , "INF"])))
    q <- apply(arr, 2, function(v) c(mean(v, na.rm = TRUE), quantile(v, c(0.025, 0.975), na.rm = TRUE)))
    tibble(party = p, SA1 = dimnames(arr)[[2]], n_k = nk, mean = q[1, ], lo = q[2, ], hi = q[3, ],
           width = hi - lo, rhat = apply(arr, 2, rh), ess = apply(arr, 2, ess),
           chain_gap = apply(apply(arr, c(2, 3), function(v) diff(quantile(v, c(0.025, 0.975), na.rm = TRUE))),
                             1, function(w) diff(range(w))))
  })) |> left_join(unif, by = c("SA1", "party"))
}
# SDs on the diagonal of a covariance matrix: each log-odds and their root mean square
vc_summary <- function(ch) {
  lo <- ch[[1]]$parties[-length(ch[[1]]$parties)]
  bind_rows(lapply(c("Sigma", "Omega", "Tau"), function(comp) {
    if (is.null(ch[[1]][[comp]])) return(NULL)
    a <- simplify2array(lapply(ch, function(x) {
      d <- t(apply(x[[comp]], 1, function(S) sqrt(diag(S)))); cbind(d, sqrt(rowMeans(d^2)))
    }))
    data.frame(component = comp, logodds = c(lo, "RMS"), mean = apply(a, 2, mean),
               lo = apply(a, 2, quantile, 0.025), hi = apply(a, 2, quantile, 0.975), rhat = apply(a, 2, rh))
  }))
}
het_summary <- function(s) {
  s <- filter(s, n_k > 20)
  s |> summarise(sd_means = 100 * sd(mean), narrower = 100 * mean(width < b_width),
                 width = 100 * median(width), rhat_gt1.1 = 100 * mean(rhat > 1.1, na.rm = TRUE), .by = party)
}
pool <- function(ch, f) do.call(rbind, lapply(ch, f))
qs <- function(x) data.frame(mean = colMeans(x), lo = apply(x, 2, quantile, 0.025), hi = apply(x, 2, quantile, 0.975))

# ---- reported fit -------------------------------------------------------------------------
ch <- lapply(files("swap"), readRDS); stopifnot(length(ch) == 4)
P <- ch[[1]]$parties; lo6 <- P[-7]; cols <- ch[[1]]$design_cols
venues <- c("ordinary", "PPVC", "postal", "absent")
rep_sa1 <- sa1_summary(ch)
saveRDS(rep_sa1, file.path(m, "reported_summary.rds"))
saveRDS(list(
  vc = vc_summary(ch),
  delta = do.call(rbind, lapply(2:4, function(v) {
    a <- simplify2array(lapply(ch, function(x) x$Delta[, , v]))
    cbind(venue = venues[v], logodds = lo6, qs(pool(ch, function(x) x$Delta[, , v])), rhat = apply(a, 2, rh))
  })),
  gamma = do.call(rbind, lapply(seq_along(cols), function(q)
    cbind(term = cols[q], logodds = lo6, qs(pool(ch, function(x) x$B[, q, ]))))),
  parties = P, design_cols = cols, n_iter = ch[[1]]$n_iter, n_warmup = ch[[1]]$n_warmup, thin = ch[[1]]$thin,
  n_chains = length(ch), prior = list(sd_sigma = ch[[1]]$prior_sd, sd_omega = ch[[1]]$prior_sd, sd_tau = 0.3)
), file.path(m, "reported_params.rds"))

# covariate surface alone against the posterior means
big <- ch[[1]]$n_k > 20
softmax <- function(E) { x <- cbind(E, 0); ex <- exp(x - apply(x, 1, max)); ex / rowSums(ex) }
formal <- function(S) { colnames(S) <- P; (S / (1 - S[, "INF"]))[big, pp] }
surf <- formal(softmax(Reduce(`+`, lapply(ch, `[[`, "g_mean")) / length(ch)))
real <- formal(Reduce(`+`, lapply(ch, function(x) apply(x$realised, c(2, 3), mean))) / length(ch))
dec <- data.frame(party = pp, sd_surface = 100 * apply(surf, 2, sd), sd_realised = 100 * apply(real, 2, sd),
                  cor = sapply(pp, function(p) cor(surf[, p], real[, p])), row.names = NULL)
dec$r2 <- dec$cor^2
saveRDS(dec, file.path(m, "reported_surface_decomp.rds"))

# design matrix of the reported model, for regressions of point estimates on the covariates
bun <- readRDS(here("analysis/sa1/model_data_bundle.rds"))
cv  <- fst::read_fst(here("common_data/Census/2021/SA1/sa1_all_covariates.fst"))
rent <- cv$sa1_rent[match(bun$sa1_ids, cv$SA1)]
bun$covariates_raw <- cbind(bun$covariates_raw, sa1_rent = rent)
rent[is.na(rent)] <- median(rent, na.rm = TRUE)
Z <- cbind(bun$Z_with_intercept[, colnames(bun$Z_with_intercept) != "sa1_indigenous"], sa1_rent = as.numeric(scale(rent)))
colnames(Z)[1] <- "intercept"
stopifnot(identical(colnames(Z)[-1], cols[-1]),
          max(abs(Z %*% (Reduce(`+`, lapply(ch, function(x) apply(x$B, c(2, 3), mean))) / 4) -
                  Reduce(`+`, lapply(ch, `[[`, "g_mean")) / 4)) < 1e-6)
bun$Z_with_intercept <- Z
saveRDS(bun, here("analysis/sa1/model_data_bundle_reported.rds"))

# ---- no polling place effects ---------------------------------------------------------------
if (length(files("swap_nobooth"))) {
  nb <- lapply(files("swap_nobooth"), readRDS)
  saveRDS(list(sa1 = sa1_summary(nb), vc = vc_summary(nb), n_chains = length(nb), n_iter = nb[[1]]$n_iter),
          file.path(m, "reported_nobooth.rds"))
}

# ---- prior profile ----------------------------------------------------------------------------
grid <- c("0.125", "0.25", "0.5", "1.0", "2.0")
prof <- lapply(grid, function(sd) {
  f <- if (sd == "0.5") files("swap") else files(paste0("swap_psd", sd))
  if (!length(f)) return(NULL)
  c2 <- if (sd == "0.5") ch else lapply(f, readRDS)
  s <- sa1_summary(c2)
  cr <- s |> filter(n_k > 20) |> inner_join(select(rep_sa1, SA1, party, ref = mean), by = c("SA1", "party")) |>
    summarise(cor_reported = cor(mean, ref), .by = party)
  list(het = het_summary(s) |> left_join(cr, by = "party") |> mutate(label = sd, prior = as.numeric(sd), n_chains = length(c2)),
       vc = vc_summary(c2) |> mutate(prior_sd = sd, prior = as.numeric(sd)))
})
prof <- prof[!sapply(prof, is.null)]
r20 <- filter(rep_sa1, n_k > 20)
profile <- list(
  het = bind_rows(lapply(prof, `[[`, "het")), vc = bind_rows(lapply(prof, `[[`, "vc")),
  prae = r20 |> inner_join(prae, by = c("SA1", "party")) |> summarise(sd = 100 * sd(prae), .by = party),
  unif = r20 |> summarise(sd = 100 * sd(b_mean), width = 100 * median(b_width), .by = party))
saveRDS(profile, file.path(m, "reported_prior_profile.rds"))
saveRDS(list(vc = filter(profile$vc, logodds == "RMS") |> select(prior_sd, component, mean, lo, hi, rhat),
             widths = select(profile$het, party, prior_sd = label, width, narrower)),
        file.path(m, "reported_prior_sensitivity.rds"))

# ---- sensitivity to the covariates --------------------------------------------------------------
alts <- list(
  indigenous = list(label = "Indigenous share in place of renter share",
                    f = sort(Sys.glob(file.path(m, "gibbs_real/booth60k/linear_booth_chain[0-9].rds")))),
  five = list(label = "Five: adds Indigenous share", f = files("rent_psd0.5")),
  ten  = list(label = "Ten: adds six further covariates", f = files("covext")))
cs <- bind_rows(lapply(alts, function(a) {
  if (!length(a$f)) return(NULL)
  s <- sa1_summary(lapply(a$f, readRDS)) |> filter(n_k > 20)
  s |> inner_join(select(rep_sa1, SA1, party, ref = mean, ref_lo = lo, ref_hi = hi), by = c("SA1", "party")) |>
    summarise(sd_means = 100 * sd(mean), narrower = 100 * mean(width < b_width), width = 100 * median(width),
              cor = cor(mean, ref), rms_change = 100 * sqrt(mean((mean - ref)^2)),
              moved_gt5 = 100 * mean(abs(mean - ref) > 0.05), inside_reported = 100 * mean(mean >= ref_lo & mean <= ref_hi),
              .by = party) |> mutate(model = a$label)
}))
saveRDS(list(alt = cs, reported = het_summary(rep_sa1)), file.path(m, "reported_covariate_sensitivity.rds"))
cat("built:", paste(list.files(m, "^reported_"), collapse = " "), "\n")
