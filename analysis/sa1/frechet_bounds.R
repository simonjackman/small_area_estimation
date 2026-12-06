# frechet_bounds.R
#
# Compute party-by-party Frechet bounds on SA1-level vote shares
# under the ADDITIVITY constraint only (not forward equation).
#
# For each SA1 k and party p, the bounds [L_{kp}, U_{kp}] give
# the range of values that:
#   theta_{kp} = sum_j B_{kj} * theta_{jkp}
# can take, consistent with:
#   Y_{jp} = sum_k A_{jk} * theta_{jkp}   (additivity)
#   theta_{jkp} >= 0, sum_p theta_{jkp} = 1  (simplex)
#   theta_{jkp} free to vary across j for same k  (no fwd eq)
#
# Per polling place, the cell-level limits are:
#   L_{jkp} = max(0, (Y[j,p] - (1-A[j,k])) / A[j,k])
#   U_{jkp} = min(1, Y[j,p] / A[j,k])
# and, because theta_{jkp} is free across j, the SA1-level bounds are
# the routing-weighted sums:
#   L_{kp} = sum_{j: A[j,k]>0} B[k,j] * L_{jkp}
#   U_{kp} = sum_{j: A[j,k]>0} B[k,j] * U_{jkp}
#
# These are ALWAYS feasible (unlike the forward equation bounds)
# and are SHARP: every value in [L_{kp}, U_{kp}] is achievable
# by some valid cell-level theta_{jkp}. They equal the
# simplex-constrained LP bounds in Frechet_bounds_simplex_additivity.R.
#
# Intersecting the per-polling-place intervals (max_j L_{jkp},
# min_j U_{jkp}) instead gives the bounds under the forward equation
# (theta_{jkp} = theta_{kp} for all j). An earlier version of this
# file computed that intersection under the additivity label.
#
# The PRAE lies within these bounds by construction:
#   L_{kp} <= PRAE_{kp} <= U_{kp}
#
# Inputs:
#   A_star    : J x K integer allocation matrix (raw counts)
#   V_counts  : J x P integer vote count matrix
#
# Outputs:
#   data frame with K*P rows, one per (SA1, party) cell

library(dplyr)
library(tidyr)
library(ggplot2)
library(parallel)

# -------------------------------------------------------
# Core computation: party-by-party Frechet bounds
# Closed-form, no LP needed
# -------------------------------------------------------

frechet_bounds_additivity <- function(A_star, V_counts,
                                       party_names = NULL,
                                       tol = 1e-10) {
  J <- nrow(A_star); K <- ncol(A_star); P <- ncol(V_counts)

  if (is.null(party_names))
    party_names <- colnames(V_counts) %||% paste0("Party", seq_len(P))

  # Derived quantities
  n_j <- rowSums(A_star)           # polling place turnout
  n_k <- colSums(A_star)           # SA1 turnout
  A   <- sweep(A_star, 1, n_j, "/") # row-normalised J x K
  Y   <- sweep(V_counts, 1, n_j, "/") # vote shares J x P
  B   <- t(sweep(A_star, 2, n_k, "/")) # K x J reverse allocation

  # PRAE: K x P
  Theta_prae <- B %*% Y

  # ---- Compute bounds ----------------------------------
  # For each SA1 k and party p:
  #   Active polling places: j where A[j,k] > tol
  #   At each active j:
  #     lb_j = max(0, (Y[j,p] - (1 - A[j,k])) / A[j,k])
  #     ub_j = min(1,  Y[j,p] / A[j,k])
  #   L_{kp} = sum over active j of B[k,j] * lb_j
  #   U_{kp} = sum over active j of B[k,j] * ub_j

  lower <- matrix(0,   K, P, dimnames = list(NULL, party_names))
  upper <- matrix(1,   K, P, dimnames = list(NULL, party_names))
  n_active <- integer(K)  # number of active PPs per SA1

  for (k in seq_len(K)) {
    active_j <- which(A[, k] > tol)
    n_active[k] <- length(active_j)

    if (length(active_j) == 0) {
      # Inactive SA1: no constraints, bounds are [0,1]
      lower[k, ] <- 0
      upper[k, ] <- 1
      next
    }

    A_k <- A[active_j, k]       # A[j,k] for active j
    Y_j <- Y[active_j, , drop=FALSE]  # Y[j,p] for active j

    for (p in seq_len(P)) {
      y_jp <- Y_j[, p]

      # Per-polling-place bounds
      lb_j <- pmax(0, (y_jp - (1 - A_k)) / A_k)
      ub_j <- pmin(1,  y_jp / A_k)

      lower[k, p] <- sum(B[k, active_j] * lb_j)
      upper[k, p] <- sum(B[k, active_j] * ub_j)

      # Flag if bounds are empty (should not happen under additivity)
      if (lower[k, p] > upper[k, p] + tol) {
        warning(sprintf(
          "Empty bounds at SA1 %d, party %s: [%.4f, %.4f]",
          k, party_names[p], lower[k,p], upper[k,p]
        ))
      }
    }
  }

  # ---- Build output data frame -------------------------
  bounds_df <- expand.grid(sa1 = seq_len(K),
                            party = party_names,
                            KEEP.OUT.ATTRS = FALSE) |>
    as_tibble() |>
    mutate(
      party  = factor(party, levels = party_names),
      n_k    = n_k[sa1],
      n_pp   = n_active[sa1],
      lower  = as.vector(lower),
      upper  = as.vector(upper),
      width  = upper - lower,
      prae   = as.vector(Theta_prae),
      # Verify PRAE lies within bounds
      prae_in_bounds = prae >= lower - tol & prae <= upper + tol,
      # Normalised position of PRAE within interval
      prae_position  = ifelse(width > tol,
                               (prae - lower) / width,
                               0.5)
    )

  bounds_df
}

# -------------------------------------------------------
# Diagnostics and summaries
# -------------------------------------------------------

frechet_diagnostics <- function(bounds_df, party_names = NULL) {

  cat("=== Frechet Bound Diagnostics (Additivity Constraint) ===\n\n")

  # ---- Width summary by party --------------------------
  cat("Bound width summary by party:\n")
  cat(sprintf("%-12s %8s %8s %8s %8s %8s %8s\n",
              "Party", "mean", "median", "min", "max",
              "w<0.10", "w<0.25"))

  width_summary <- bounds_df |>
    group_by(party) |>
    summarise(
      mean_w   = mean(width),
      med_w    = median(width),
      min_w    = min(width),
      max_w    = max(width),
      pct_lt10 = mean(width < 0.10) * 100,
      pct_lt25 = mean(width < 0.25) * 100,
      .groups  = "drop"
    )

  for (i in seq_len(nrow(width_summary))) {
    cat(sprintf("%-12s %8.3f %8.3f %8.3f %8.3f %7.1f%% %7.1f%%\n",
                width_summary$party[i],
                width_summary$mean_w[i],
                width_summary$med_w[i],
                width_summary$min_w[i],
                width_summary$max_w[i],
                width_summary$pct_lt10[i],
                width_summary$pct_lt25[i]))
  }

  # ---- PRAE position check -----------------------------
  cat("\nPRAE within bounds check:\n")
  prae_check <- bounds_df |>
    group_by(party) |>
    summarise(
      all_in   = all(prae_in_bounds),
      pct_in   = mean(prae_in_bounds) * 100,
      mean_pos = mean(prae_position),  # should be ~0.5 if centred
      .groups  = "drop"
    )

  for (i in seq_len(nrow(prae_check))) {
    cat(sprintf("  %-10s: %s  (%.1f%% in bounds, mean position=%.3f)\n",
                prae_check$party[i],
                ifelse(prae_check$all_in[i], "ALL IN", "SOME OUT"),
                prae_check$pct_in[i],
                prae_check$mean_pos[i]))
  }

  # ---- Identification summary --------------------------
  cat("\nIdentification: fraction of SA1-party cells by bound width:\n")
  cat(sprintf("%-12s %10s %10s %10s %10s\n",
              "Party", "<0.05", "<0.10", "<0.20", "<0.50"))

  for (p in levels(bounds_df$party)) {
    w <- bounds_df$width[bounds_df$party == p]
    cat(sprintf("%-12s %9.1f%% %9.1f%% %9.1f%% %9.1f%%\n",
                p,
                mean(w < 0.05)*100,
                mean(w < 0.10)*100,
                mean(w < 0.20)*100,
                mean(w < 0.50)*100))
  }

  # ---- SA1-level: most and least identified -----------
  cat("\nTop 10 most identified SA1s (narrowest mean bound width):\n")
  sa1_summary <- bounds_df |>
    group_by(sa1) |>
    summarise(
      n_k       = first(n_k),
      n_pp      = first(n_pp),
      mean_width = mean(width),
      min_width  = min(width),
      .groups    = "drop"
    ) |>
    arrange(mean_width)

  print(head(sa1_summary, 10))

  cat("\nTop 10 least identified SA1s (widest mean bound width):\n")
  print(head(arrange(sa1_summary, desc(mean_width)), 10))

  invisible(list(
    width_summary = width_summary,
    prae_check    = prae_check,
    sa1_summary   = sa1_summary
  ))
}

# -------------------------------------------------------
# Visualisation
# -------------------------------------------------------

plot_frechet_bounds <- function(bounds_df, A_star, V_counts,
                                 party_sel  = NULL,
                                 n_sa1_show = 80,
                                 title      = NULL) {

  n_k <- colSums(A_star)
  n_j <- rowSums(A_star)
  A   <- sweep(A_star, 1, n_j, "/")

  # Self-coherence H*_k (SA1-level)
  H_star_k <- rowSums(sweep(A_star^2, 1, n_j, "/")) / n_k

  # Attach to bounds
  bounds_df <- bounds_df |>
    mutate(H_star = H_star_k[sa1])

  if (!is.null(party_sel)) {
    bounds_df <- bounds_df |>
      filter(party %in% party_sel)
  }

  # Select SA1s to show: stratified sample across n_k distribution
  sa1_show <- bounds_df |>
    distinct(sa1, n_k) |>
    slice(round(seq(1, n(), length.out = min(n_sa1_show, n())))) |>
    pull(sa1)

  plot_data <- bounds_df |>
    filter(sa1 %in% sa1_show) |>
    group_by(party) |>
    mutate(rank = rank(prae)) |>
    ungroup()

  # ---- Plot 1: Caterpillar (bounds + PRAE) -------------
  p1 <- ggplot(plot_data,
               aes(x = rank, colour = H_star)) +
    geom_linerange(aes(ymin = lower, ymax = upper),
                   linewidth = 0.4, alpha = 0.7) +
    geom_point(aes(y = prae), size = 0.6,
               colour = "black", alpha = 0.8) +
    scale_colour_viridis_c(
      name   = expression(H[k]^"*"),
      option = "plasma"
    ) +
    facet_wrap(~party, scales = "free_y") +
    labs(
      x     = "SA1 (ordered by PRAE)",
      y     = "Vote share",
      title = title %||%
              "Frechet bounds with PRAE (black dot)",
      subtitle = "Colour = SA1 self-coherence H*_k"
    ) +
    theme_minimal(base_size = 11) +
    theme(legend.position = "right",
          panel.grid.minor = element_blank())

  # ---- Plot 2: Bound width vs SA1 size ----------------
  sa1_bounds <- bounds_df |>
    group_by(sa1, n_k, H_star) |>
    summarise(mean_width = mean(width), .groups = "drop")

  p2 <- ggplot(sa1_bounds,
               aes(x = n_k, y = mean_width, colour = H_star)) +
    geom_point(alpha = 0.6, size = 1.5) +
    scale_x_log10() +
    scale_colour_viridis_c(
      name   = expression(H[k]^"*"),
      option = "plasma"
    ) +
    labs(
      x     = "SA1 turnout n_k (log scale)",
      y     = "Mean Frechet bound width",
      title = "Identification by SA1 size and self-coherence"
    ) +
    theme_minimal(base_size = 11)

  # ---- Plot 3: PRAE position within bounds ------------
  p3 <- ggplot(bounds_df,
               aes(x = prae_position, fill = party)) +
    geom_histogram(bins = 30, alpha = 0.7,
                   colour = "white", linewidth = 0.2) +
    geom_vline(xintercept = 0.5, lty = 2, colour = "red") +
    facet_wrap(~party, scales = "free_y") +
    labs(
      x     = "PRAE position within Frechet interval (0=lower, 1=upper)",
      y     = "Count",
      title = "PRAE centred within Frechet bounds?",
      subtitle = "Should cluster around 0.5 if unbiased"
    ) +
    theme_minimal(base_size = 11) +
    theme(legend.position = "none")

  list(caterpillar = p1,
       width_by_sa1 = p2,
       prae_position = p3)
}

# -------------------------------------------------------
# Compare Frechet bounds vs SIS empirical quantiles
# Shows that SIS is supported on the Frechet bounds
# -------------------------------------------------------

compare_frechet_sis <- function(bounds_df, theta_k_sis,
                                 party_names = NULL,
                                 quantile_probs = c(0.025, 0.975)) {

  # theta_k_sis: B x K x P array of SIS-marginalised samples
  B <- dim(theta_k_sis)[1]
  K <- dim(theta_k_sis)[2]
  P <- dim(theta_k_sis)[3]

  if (is.null(party_names))
    party_names <- levels(bounds_df$party)

  cat("=== Frechet bounds vs SIS empirical support ===\n\n")

  # Compute SIS empirical quantiles
  sis_lower <- apply(theta_k_sis, c(2,3), min)   # K x P
  sis_upper <- apply(theta_k_sis, c(2,3), max)   # K x P
  sis_q025  <- apply(theta_k_sis, c(2,3),
                     quantile, quantile_probs[1]) # K x P
  sis_q975  <- apply(theta_k_sis, c(2,3),
                     quantile, quantile_probs[2]) # K x P

  cat(sprintf("SIS samples: B=%d\n\n", B))
  cat(sprintf("%-12s %10s %10s %10s %10s\n",
              "Party",
              "Frechet_w",
              "SIS_range",
              "SIS_95CI",
              "Ratio"))

  for (p in seq_len(P)) {
    frechet_w <- bounds_df$width[bounds_df$party == party_names[p]]
    sis_range <- sis_upper[,p] - sis_lower[,p]
    sis_ci    <- sis_q975[,p]  - sis_q025[,p]

    cat(sprintf("%-12s %10.3f %10.3f %10.3f %10.3f\n",
                party_names[p],
                mean(frechet_w),
                mean(sis_range),
                mean(sis_ci),
                mean(sis_ci) / mean(frechet_w)))
  }

  # Check: are SIS samples within Frechet bounds?
  cat("\nFraction of SIS samples within Frechet bounds:\n")
  for (p in seq_len(P)) {
    lb_p  <- matrix(bounds_df$lower[bounds_df$party==party_names[p]],
                    B, K, byrow=TRUE)
    ub_p  <- matrix(bounds_df$upper[bounds_df$party==party_names[p]],
                    B, K, byrow=TRUE)
    in_bounds <- theta_k_sis[,,p] >= lb_p - 1e-8 &
                 theta_k_sis[,,p] <= ub_p + 1e-8
    cat(sprintf("  %-10s: %.1f%%\n",
                party_names[p], 100*mean(in_bounds)))
  }

  invisible(list(
    sis_lower = sis_lower,
    sis_upper = sis_upper,
    sis_q025  = sis_q025,
    sis_q975  = sis_q975
  ))
}

# -------------------------------------------------------
# Main entry point
# -------------------------------------------------------

compute_frechet <- function(A_star, V_counts,
                             party_names     = NULL,
                             theta_k_sis     = NULL,
                             plot            = TRUE,
                             verbose         = TRUE) {

  if (is.null(party_names))
    party_names <- colnames(V_counts) %||%
                   paste0("Party", seq_len(ncol(V_counts)))

  # Compute bounds
  cat("Computing Frechet bounds...\n")
  t0 <- proc.time()
  bounds <- frechet_bounds_additivity(A_star, V_counts,
                                       party_names = party_names)
  elapsed <- (proc.time() - t0)["elapsed"]
  cat(sprintf("Done in %.2fs\n\n", elapsed))

  # Diagnostics
  if (verbose) {
    diag <- frechet_diagnostics(bounds, party_names)
  }

  # Plots
  plots <- NULL
  if (plot) {
    plots <- plot_frechet_bounds(bounds, A_star, V_counts)
    print(plots$caterpillar)
  }

  # SIS comparison
  if (!is.null(theta_k_sis)) {
    sis_comp <- compare_frechet_sis(bounds, theta_k_sis,
                                     party_names = party_names)
  }

  invisible(list(
    bounds  = bounds,
    diag    = if (verbose) diag else NULL,
    plots   = plots
  ))
}

# Utility: %||% operator if not already defined
`%||%` <- function(a, b) if (!is.null(a)) a else b

# -------------------------------------------------------
# Example usage
# -------------------------------------------------------

load(here("data/t_wentworth_mat_adjusted.RData"), verbose = TRUE)
A_star <- A_raw
if (FALSE) {

  result <- compute_frechet(
    A_star      = A_star,
    V_counts    = V_counts,
    party_names = dimnames(V_counts)[[2]],
    plot        = TRUE,
    verbose     = TRUE
  )

  # Access bounds
  head(result$bounds)

  # Bounds for a specific party
  result$bounds |>
    filter(party == "ALP") |>
    arrange(width) |>
    head(10)

  # Compare with SIS samples (if available)
  # theta_k_sis: B x K x P array from marginalise_theta()
  compute_frechet(
    A_star      = A_star,
    V_counts    = V_counts,
    party_names = c("ALP","LP","GRN","ON","Teal","IND","INF"),
    theta_k_sis = theta_k_sis
  )
}
