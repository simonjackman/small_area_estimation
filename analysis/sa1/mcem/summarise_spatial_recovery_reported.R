# Summarise check_spatial_recovery_reported.R: for each scenario and replicate, compare the
# reported model ("base") with the penalised spatial surface ("pen") on coverage of the true
# realised SA1 shares, interval width and error. Uses whatever replicates have both chains
# of both fits on disk.
#
# Run:  Rscript analysis/sa1/mcem/summarise_spatial_recovery_reported.R

suppressMessages({ library(here); library(dplyr) })
d <- here("analysis/sa1/mcem/gibbs_real/recovery_spatial_reported")
pp <- c("Teal", "LP", "ALP", "GRN")
one <- function(s, r, f) {
  fl <- file.path(d, sprintf("%s_r%d_%s_chain%d.rds", s, r, f, 1:2))
  if (!all(file.exists(fl))) return(NULL)
  ch <- lapply(fl, readRDS); tr <- ch[[1]]$truth; nk <- ch[[1]]$n_k; big <- nk > 20
  # shares of all votes, as simulated (truth and draws on the same basis)
  R  <- do.call(abind::abind, c(lapply(ch, `[[`, "realised"), along = 1))
  m  <- apply(R, c(2, 3), mean); lo <- apply(R, c(2, 3), quantile, 0.025); hi <- apply(R, c(2, 3), quantile, 0.975)
  colnames(tr$share) <- colnames(m)
  rh <- function(v) posterior::rhat(sapply(ch, `[[`, v))
  bind_rows(lapply(pp, function(p) tibble(
    scenario = s, rep = r, fit = f, party = p,
    cover = 100 * mean((tr$share[, p] >= lo[, p] & tr$share[, p] <= hi[, p])[big]),
    width = 100 * median((hi - lo)[big, p]),
    rmse  = 100 * sqrt(weighted.mean((m[, p] - tr$share[, p])^2, nk)),
    sigma = mean(unlist(lapply(ch, `[[`, "sigma"))), sigma_true = tr$sigma, rhat_sigma = rh("sigma"),
    omega = mean(unlist(lapply(ch, `[[`, "omega"))), omega_true = tr$omega, rhat_omega = rh("omega"))))
}
grid <- expand.grid(s = c("spatial", "nospatial"), r = 1:4, f = c("base", "pen"), stringsAsFactors = FALSE)
res <- bind_rows(Map(one, grid$s, grid$r, grid$f))
stopifnot(nrow(res) > 0)
saveRDS(res, here("analysis/sa1/mcem/reported_spatial_recovery.rds"))

cat("Replicates complete:\n"); print(as.data.frame(count(distinct(res, scenario, rep, fit), scenario, fit)))
cat("\nMean over replicates (range), by scenario, fit and party\n")
f <- function(x, k = 1) sprintf(paste0("%.", k, "f (%.", k, "f-%.", k, "f)"), mean(x), min(x), max(x))
print(as.data.frame(res |> summarise(coverage = f(cover, 0), width = f(width, 0), rmse = f(rmse), n = n(),
                                     .by = c(scenario, party, fit)) |> arrange(scenario, party, fit)), row.names = FALSE)
cat("\nVariance components (RMS SD): mean over replicates; worst R-hat\n")
print(as.data.frame(res |> distinct(scenario, rep, fit, sigma, sigma_true, omega, omega_true, rhat_sigma, rhat_omega) |>
  summarise(sigma_true = mean(sigma_true), sigma = mean(sigma), omega_true = mean(omega_true), omega = mean(omega),
            max_rhat = max(rhat_sigma, rhat_omega), .by = c(scenario, fit))), digits = 2, row.names = FALSE)
cat("\nPaired differences, pen minus base, per replicate (negative width/rmse = pen better)\n")
w <- res |> select(scenario, rep, fit, party, cover, width, rmse) |>
  tidyr::pivot_wider(names_from = fit, values_from = c(cover, width, rmse)) |> na.omit()
print(as.data.frame(w |> summarise(d_cover = f(cover_pen - cover_base, 0), d_width = f(width_pen - width_base),
                                   d_rmse = f(rmse_pen - rmse_base, 2), pen_lower_rmse = sum(rmse_pen < rmse_base), n = n(),
                                   .by = c(scenario, party))), row.names = FALSE)
