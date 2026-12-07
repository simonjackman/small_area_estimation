# Diagnostics for the polling place effects beta_j in the reported fit (linear_booth,
# chains in gibbs_real/booth60k).
#
# 1. Where do the voters at each polling place come from? Number of SA1s, the fewest SA1s
#    that account for half the votes, the share from the 5 largest contributing SA1s, and
#    (for polling places with a location) the share from SA1s whose centroid lies within
#    1 and 2 km.
# 2. Is the polling place effect related to the residuals of the SA1s that supply its
#    voters? Correlation across polling places of beta_j with the turnout-weighted mean
#    SA1 residual, by log-odds and by kind of polling place.
#
# The SA1 residual is approximate. The chains keep only the posterior mean of
# softmax(eta_k), not draws of eta_k, so the residual is
#   log-odds(posterior mean of softmax(eta_k)) - Z %*% posterior mean of B,
# averaged over chains. The correlation is computed with the posterior mean of beta_j and
# again for every posterior draw of beta_j (residual held at that approximation), so the
# reported interval reflects uncertainty in beta_j only.
#
# Run:  Rscript analysis/sa1/mcem/check_booth_effect_diagnostic.R
# Output: analysis/sa1/mcem/booth_effect_diagnostic.rds

suppressMessages({library(here); library(sf)})

b   <- readRDS(here("analysis/sa1/model_data_bundle.rds"))
A   <- b$A_raw
J   <- nrow(A); K <- ncol(A)
n_j <- rowSums(A)
pp  <- rownames(A)

# kind of polling place: the model's "ordinary" type also holds four sorts of tally that
# are not election-day polling places
kind <- c("election day", "PPVC", "postal", "absent")[b$venue_type]
kind[b$venue_type == 1L & grepl("^Pre-Poll$|^Provisional$|Hospital Team|Mobile Team", pp)] <- "other declaration / mobile"

# ---- 1. where voters come from ------------------------------------------------------

shp <- st_read(here("data/2025/wentworth/sa1_wentworth_shp.json"), quiet = TRUE)
cen <- suppressWarnings(st_centroid(st_geometry(shp)))[match(b$sa1_ids, shp$SA1)]
loc <- st_read(here("data/2025/wentworth/pp_wentworth.json"), quiet = TRUE)
loc <- loc[match(pp, loc$pp_nm), ]
D   <- matrix(NA_real_, J, K)                        # km, polling place to SA1 centroid
has <- !is.na(loc$pp_nm)
D[has, ] <- units::drop_units(st_distance(st_geometry(loc)[has], cen)) / 1000
# a location is usable only if it lies in or near the division
located <- has & apply(D, 1, min) < 5

conc <- do.call(rbind, lapply(seq_len(J), function(j) {
  a <- sort(A[j, A[j, ] > 0], decreasing = TRUE)
  w <- A[j, ] / n_j[j]
  data.frame(
    pp = pp[j], kind = kind[j], votes = n_j[j], n_sa1 = length(a),
    n_half     = which(cumsum(a) >= n_j[j] / 2)[1],          # fewest SA1s holding half the votes
    top5       = sum(head(a, 5)) / n_j[j],
    top1       = a[1] / n_j[j],
    within_1km = if (located[j]) sum(w[D[j, ] <= 1]) else NA,
    within_2km = if (located[j]) sum(w[D[j, ] <= 2]) else NA,
    median_km  = if (located[j]) { o <- order(D[j, ]); D[j, o][which(cumsum(w[o]) >= 0.5)[1]] } else NA
  )
}))

med <- function(x) median(x, na.rm = TRUE)
conc_summary <- do.call(rbind, lapply(split(conc, conc$kind), function(d) data.frame(
  kind = d$kind[1], n = nrow(d), located = sum(!is.na(d$within_1km)), votes = med(d$votes),
  n_sa1 = med(d$n_sa1), n_half = med(d$n_half), top5 = med(d$top5),
  within_1km = med(d$within_1km), within_2km = med(d$within_2km), median_km = med(d$median_km))))

# ---- 2. polling place effects and SA1 residuals -------------------------------------

files <- here("analysis/sa1/mcem/gibbs_real/booth60k", sprintf("linear_booth_chain%d.rds", 1:4))
ch    <- lapply(files, readRDS)
parties <- ch[[1]]$parties; Pm1 <- length(parties) - 1L
stopifnot(identical(parties[Pm1 + 1L], "Teal"), all(sapply(ch, function(x) identical(dim(x$b)[2], J))))

res <- Reduce(`+`, lapply(ch, function(x) log(x$latent$mean[, 1:Pm1] / x$latent$mean[, Pm1 + 1L]) - x$g_mean)) / length(ch)
rbar <- (A / n_j) %*% res                            # J x (P-1): turnout-weighted mean SA1 residual
bdraw <- do.call(rbind, lapply(ch, function(x) matrix(x$b, nrow = dim(x$b)[1])))
dim(bdraw) <- c(nrow(bdraw), J, Pm1)
bmean <- apply(bdraw, c(2, 3), mean)
bsd   <- apply(bdraw, c(2, 3), sd)
dimnames(bmean) <- dimnames(bsd) <- dimnames(rbar) <- list(pp, parties[1:Pm1])

min_votes <- 100
groups <- list(`election day` = which(kind == "election day" & n_j > min_votes),
               PPVC           = which(kind == "PPVC" & n_j > min_votes))
cors <- do.call(rbind, lapply(names(groups), function(g) {
  idx <- groups[[g]]
  do.call(rbind, lapply(seq_len(Pm1), function(p) {
    r  <- cor(bmean[idx, p], rbar[idx, p])
    rd <- apply(bdraw[, idx, p], 1, cor, y = rbar[idx, p])
    se <- 1 / sqrt(length(idx) - 3)
    data.frame(kind = g, logodds = parties[p], n = length(idx),
               sd_effect = sd(bmean[idx, p]), mean_post_sd = mean(bsd[idx, p]), sd_resid = sd(rbar[idx, p]),
               cor = r, fisher_lo = tanh(atanh(r) - 1.96 * se), fisher_hi = tanh(atanh(r) + 1.96 * se),
               spearman = cor(bmean[idx, p], rbar[idx, p], method = "spearman"),
               draw_mean = mean(rd), draw_lo = quantile(rd, 0.025, names = FALSE),
               draw_hi = quantile(rd, 0.975, names = FALSE))
  }))
}))

saveRDS(list(conc = conc, conc_summary = conc_summary, cors = cors, effect_mean = bmean, effect_sd = bsd,
             mean_sa1_resid = rbar, kind = kind, min_votes = min_votes),
        here("analysis/sa1/mcem/booth_effect_diagnostic.rds"))

num <- function(d, k = 2) { d[] <- lapply(d, function(x) if (is.numeric(x)) round(x, k) else x); d }
cat("\nPolling places by kind\n"); print(table(kind))
cat("\nPolling places with no usable location:\n"); print(pp[!located])
cat("\nWhere voters come from: medians across polling places of each kind\n")
print(num(conc_summary), row.names = FALSE)
cat("\nElection-day polling places: distribution across polling places\n")
ed <- conc[conc$kind == "election day", ]
print(round(sapply(ed[c("n_sa1", "n_half", "top1", "top5", "within_1km", "within_2km", "median_km")],
                   quantile, c(0, 0.25, 0.5, 0.75, 1), na.rm = TRUE), 2))
cat(sprintf("\nPolling place effect against turnout-weighted mean SA1 residual (votes > %d)\n", min_votes))
print(num(cors), row.names = FALSE)
