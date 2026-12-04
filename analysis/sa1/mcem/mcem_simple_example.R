# mcem_simple_example.R
#
# Cookbook MCEM example: probit regression via data augmentation
# (Albert & Chib 1993)
#
# Model:
#   y_i ~ Bernoulli(Phi(x_i' beta))
#
# Equivalent latent-variable representation:
#   z_i = x_i' beta + epsilon_i,  epsilon_i ~ N(0, 1)
#   y_i = I(z_i > 0)
#
# E-step (Monte Carlo): draw M samples of z_i from truncated normal
#   z_i | y_i=1, beta  ~  TN( x_i'beta,  1,  [0,  Inf) )
#   z_i | y_i=0, beta  ~  TN( x_i'beta,  1, (-Inf, 0] )
#
# M-step: OLS of z_bar on X  (closed form, exact)
#   beta <- (X'X)^{-1} X' E[z | y, beta]
#
# This is the simplest possible genuine MCEM because:
#   - The E-step has no closed form for beta estimation
#     (we need E[z_i|y_i,beta], but doing it by MC mimics the MCEM workflow)
#   - The M-step is exact OLS
#   - True parameter values are known -> easy to assess convergence
#   - The effect of M on trace noise is very visible

library(tidyverse)

set.seed(4219)

# ── 1. Simulate data ──────────────────────────────────────────────────────────

n         <- 400
beta_true <- c(intercept = -0.4, x1 = 1.2, x2 = -0.8)

X <- cbind(1, matrix(rnorm(n * 2), n, 2))
colnames(X) <- c("intercept", "x1", "x2")

p_true <- pnorm(X %*% beta_true)
y      <- rbinom(n, 1, p_true)
cat(sprintf("n=%d, %d events (%.0f%%)\n", n, sum(y), 100*mean(y)))

# ── 2. Truncated normal sampler ───────────────────────────────────────────────

rtnorm <- function(n_samp, mu, lower = -Inf, upper = Inf) {
  # Inverse CDF method — numerically stable
  p_lo <- pnorm(lower, mu)
  p_hi <- pnorm(upper, mu)
  qnorm(runif(n_samp, p_lo, p_hi), mu)
}

# ── 3. MCEM ───────────────────────────────────────────────────────────────────

mcem_probit <- function(X, y, M_schedule, beta_init = NULL, verbose = TRUE) {

  n    <- nrow(X)
  p    <- ncol(X)
  beta <- if (!is.null(beta_init)) beta_init else rep(0, p)
  XtX_inv <- solve(crossprod(X))

  history <- vector("list", length(M_schedule))

  for (iter in seq_along(M_schedule)) {

    M    <- M_schedule[[iter]]
    mu_i <- as.vector(X %*% beta)

    # ── E-step: M draws of z_i per observation ────────────────────────────────
    # Draw in two vectorised blocks (events and non-events)
    z_bar <- numeric(n)
    pos <- y == 1;  neg <- y == 0

    # Accumulate mean z via Welford-style update to avoid storing n x M matrix
    z_mean_pos <- matrix(rtnorm(sum(pos) * M, mu_i[pos], lower = 0), sum(pos), M) |> rowMeans()
    z_mean_neg <- matrix(rtnorm(sum(neg) * M, mu_i[neg], upper = 0), sum(neg), M) |> rowMeans()
    z_bar[pos] <- z_mean_pos
    z_bar[neg] <- z_mean_neg

    # ── M-step: OLS ───────────────────────────────────────────────────────────
    beta_new <- as.vector(XtX_inv %*% crossprod(X, z_bar))
    names(beta_new) <- colnames(X)

    delta <- max(abs(beta_new - beta))
    beta  <- beta_new

    history[[iter]] <- list(iter = iter, M = M, beta = beta, delta = delta)

    if (verbose && (iter %% 10 == 0 || iter <= 5))
      cat(sprintf("Iter %3d (M=%4d): beta=[%s]  max|Δ|=%.4f\n",
                  iter, M,
                  paste(sprintf("%.3f", beta), collapse=", "),
                  delta))
  }

  list(beta = beta, history = history)
}

# ── 4. Run with increasing M schedule ─────────────────────────────────────────
#
# Textbook advice: start small to move quickly toward the MLE, then
# ramp M up to reduce MC noise and allow convergence.  Do NOT decrease
# M after a high-M phase — this re-introduces noise and can cause drift.

M_schedule <- c(
  rep(   5,  20),   # phase 1: very noisy, fast exploration
  rep(  25,  20),   # phase 2: less noisy, approaches MLE
  rep( 100,  30),   # phase 3: near-convergent
  rep( 500,  30),   # phase 4: tight fluctuation around MLE
  rep(2000,  20)    # phase 5: essentially converged
)

fit_mcem <- mcem_probit(X, y, M_schedule)

cat("\nTrue beta:      ", beta_true, "\n")
cat("Estimated beta: ", round(fit_mcem$beta, 3), "\n")

# ── 5. Build history data frame ───────────────────────────────────────────────

M_phase_starts <- cumsum(c(1, rle(M_schedule)$lengths))
M_phase_starts <- M_phase_starts[-length(M_phase_starts)]  # drop trailing

history_df <- bind_rows(lapply(fit_mcem$history, function(h) {
  as_tibble(c(list(iter = h$iter, M = h$M, delta = h$delta),
              as.list(h$beta)))
}))

# ── 6. Traceplots ─────────────────────────────────────────────────────────────
#
# Well-behaved MCEM traceplots have three signatures:
#
#  (a) Trend:       the trace moves toward the MLE early (large oscillations,
#                   directional drift in phase 1-2)
#  (b) Narrowing:   oscillation amplitude shrinks as M increases — noise is
#                   O(1/sqrt(M)), so doubling M reduces amplitude by ~30%
#  (c) Plateau:     at large M the trace fluctuates around a stable level;
#                   that level should agree with the analytic MLE (shown here
#                   via glm() as a reference)
#
# Red flags:
#  - Continued drift at large M  -> M still too small, or numerical issue
#  - Sudden jumps at M transitions -> M jumped too fast
#  - Non-convergent oscillation   -> learning rate / step size issue (SAEM)

# Analytic MLE via glm for comparison
mle <- coef(glm(y ~ X[,-1], family = binomial(link = "probit")))
names(mle) <- c("intercept", "x1", "x2")

# Phase boundary x-positions for shading
phases <- tibble(
  M_val  = rle(M_schedule)$values,
  length = rle(M_schedule)$lengths
) |>
  mutate(
    start = cumsum(lag(length, default = 0)) + 1,
    end   = cumsum(length),
    label = paste0("M=", M_val)
  )

plot_df <- history_df |>
  pivot_longer(c(intercept, x1, x2), names_to = "param", values_to = "value") |>
  mutate(param = factor(param, levels = c("intercept", "x1", "x2"),
                        labels = c("β[0] (intercept)", "β[1]", "β[2]")))

true_df <- tibble(
  param   = factor(names(beta_true),
                   levels = c("intercept", "x1", "x2"),
                   labels = c("β[0] (intercept)", "β[1]", "β[2]")),
  truth   = beta_true,
  mle_val = mle
)

ggplot() +
  # Phase shading
  geom_rect(
    data = phases,
    aes(xmin = start, xmax = end, ymin = -Inf, ymax = Inf,
        fill = factor(M_val)),
    alpha = 0.08, inherit.aes = FALSE
  ) +
  # True parameter value
  geom_hline(data = true_df, aes(yintercept = truth),
             linetype = "dashed", colour = "firebrick", linewidth = 0.5) +
  # Analytic MLE
  geom_hline(data = true_df, aes(yintercept = mle_val),
             linetype = "dotted", colour = "steelblue", linewidth = 0.5) +
  # MCEM trace
  geom_line(data = plot_df, aes(iter, value), linewidth = 0.4) +
  facet_wrap(~ param, ncol = 1, scales = "free_y",
             labeller = label_parsed) +
  scale_fill_brewer(palette = "Set2", name = "M") +
  labs(
    title    = "MCEM probit — parameter traceplots",
    subtitle = "Red dashed = true value · Blue dotted = analytic MLE (glm)\nShading shows M phases",
    x = "MCEM iteration", y = "Estimate"
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom")

# ── 7. delta (max parameter change) over iterations ──────────────────────────
#
# A well-behaved run shows delta trending toward zero, then fluctuating
# at a noise floor set by MC error (floor drops when M increases).

ggplot(history_df, aes(iter, delta)) +
  geom_rect(
    data = phases,
    aes(xmin = start, xmax = end, ymin = -Inf, ymax = Inf,
        fill = factor(M_val)),
    alpha = 0.10, inherit.aes = FALSE
  ) +
  geom_line(linewidth = 0.4) +
  scale_y_log10() +
  scale_fill_brewer(palette = "Set2", name = "M") +
  labs(
    title    = "MCEM convergence: max|Δβ| per iteration",
    subtitle = "Log scale — noise floor drops as M increases",
    x = "Iteration", y = "max|Δβ|  (log scale)"
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom")
