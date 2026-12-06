# gibbs_sa1.R
#
# Gibbs sampler for the three-level model with hard booth margins:
#
#   eta_k  ~ N(B' z_k, Sigma)                               SA1 level, linear in covariates
#   eta_jk = eta_k + delta_v(j) + xi_jk,  xi ~ N(0, Omega)  cell level
#   y_jk   ~ Multinomial(n_jk, softmax(eta_jk))
#   sum_k y_jk = V_j                                        observed booth totals, exact
#
# With booth_effect = TRUE the cell level gains a booth effect, b_j ~ N(0, Tau):
#   eta_jk = eta_k + delta_v(j) + b_j + xi_jk
# b_j is fixed at zero for venue types with a single booth (postal, absent), where it
# cannot be told apart from the venue offset. b_j and Tau are updated in gs_update_par
# (conjugate draws plus shift and rescaling Metropolis moves).
#
# Latent quantities, one sweep (gs_sweep):
#   1. tables y | eta_jk, margins     exact 2 x 2 conditional updates (table_swap.c)
#   2. eta_jk | y_jk, eta_k           elliptical slice sampling, cell by cell
#   3. eta_k | eta_jk                 conjugate Gaussian draw
#   4. eta_k with xi held fixed       elliptical slice sampling (non-centred move)
#
# Parameters (gs_update_par): B, Sigma, delta, Omega from their conjugate conditionals
# (flat priors on B and delta, inverse-Wishart on Sigma and Omega), plus Metropolis
# moves that rescale Sigma or Omega, or shift a venue offset, with the standardised
# effects held fixed. Those moves are needed because the booth totals say little about
# the variance components, so the conjugate updates alone mix very slowly.
#
# The IPF-based MCEM in mcem_sa1.R never uses Sigma in its E-step and reports variance
# components that do not depend on the truth; see check_sigma_recovery.R.
#
# Usage:
#   source(here("analysis/sa1/mcem/gibbs_sa1.R"))
#   dat <- gs_data(A_raw, V_counts, Z_with_intercept, venue_type)   # reference party last
#   fit <- gibbs_sa1(dat, n_iter = 6000L, n_warmup = 2000L)

gs_load_so <- function(path = here::here("analysis/sa1/mcem/table_swap.so")) {
  if (!is.loaded("table_swap_sweeps")) dyn.load(path)
  invisible(TRUE)
}

# ---- data ---------------------------------------------------------------------

gs_data <- function(A_raw, V_counts, Z, venue_type) {
  stopifnot(all(rowSums(A_raw) == rowSums(V_counts)))
  pairs <- which(A_raw > 0, arr.ind = TRUE)
  pairs <- pairs[order(pairs[, 1], pairs[, 2]), , drop = FALSE]   # stacked booth by booth
  J <- nrow(A_raw); K <- ncol(A_raw)
  list(
    J = J, K = K, P = ncol(V_counts), N = nrow(pairs),
    cj = as.integer(pairs[, 1]), ck = as.integer(pairs[, 2]),
    cn = as.integer(A_raw[pairs]), cv = as.integer(venue_type[pairs[, 1]]),
    start = as.integer(c(0L, cumsum(tabulate(pairs[, 1], J)))),
    n_k = as.numeric(colSums(A_raw)), m_k = tabulate(pairs[, 2], K),
    # booths that can carry a booth effect: a venue type with a single booth (postal, absent)
    # already has its own offset
    bfree = which(tabulate(venue_type)[venue_type] > 1L),
    nv = length(unique(venue_type)), V = V_counts, Z = Z,
    sa1 = colnames(A_raw), parties = colnames(V_counts)
  )
}

# Any feasible integer table for each booth (north-west corner rule)
gs_init_tables <- function(dat) {
  y <- matrix(0L, dat$N, dat$P)
  for (j in seq_len(dat$J)) {
    rows <- (dat$start[j] + 1L):dat$start[j + 1L]
    r <- dat$cn[rows]; cc <- as.integer(dat$V[j, ])
    i <- 1L; p <- 1L
    while (i <= length(rows) && p <= dat$P) {
      x <- min(r[i], cc[p])
      y[rows[i], p] <- y[rows[i], p] + x
      r[i] <- r[i] - x; cc[p] <- cc[p] - x
      if (r[i] == 0L) i <- i + 1L else p <- p + 1L
    }
  }
  y
}

# ---- numerical helpers ----------------------------------------------------------

gs_lse0 <- function(eta) {          # log(1 + sum_p exp(eta_p)), row-wise, stable
  mx <- pmax(0, do.call(pmax, asplit(eta, 2)))
  mx + log(exp(-mx) + rowSums(exp(eta - mx)))
}
gs_softmax <- function(eta) exp(cbind(eta, 0) - gs_lse0(eta))
gs_ll_cell <- function(eta, y, n) rowSums(y[, -ncol(y), drop = FALSE] * eta) - n * gs_lse0(eta)

# Elliptical slice sampling (Murray, Adams & MacKay 2010), vectorised over rows.
# Prior for each row is N(mean, t(L) %*% L); llfun returns one log-likelihood per row.
gs_ess <- function(f, mean, L, llfun, max_shrink = 60L) {
  n <- nrow(f); d <- ncol(f)
  nu  <- matrix(rnorm(n * d), n, d) %*% L
  thr <- llfun(f) + log(runif(n))
  th  <- runif(n, 0, 2 * pi); lo <- th - 2 * pi; hi <- th
  f0  <- f - mean
  act <- seq_len(n)
  for (it in seq_len(max_shrink)) {
    fp <- f
    fp[act, ] <- f0[act, , drop = FALSE] * cos(th[act]) + nu[act, , drop = FALSE] * sin(th[act]) +
      mean[act, , drop = FALSE]
    ok <- llfun(fp)[act] > thr[act]
    f[act[ok], ] <- fp[act[ok], ]
    act <- act[!ok]
    if (!length(act)) break
    neg <- th[act] < 0
    lo[act[neg]] <- th[act[neg]]; hi[act[!neg]] <- th[act[!neg]]
    th[act] <- runif(length(act), lo[act], hi[act])
  }
  f
}

gs_riwish <- function(df, S) solve(rWishart(1, df, solve(S))[, , 1])

# Cell-level offset: venue-type offset plus, when the model has one, the booth effect b_j ~ N(0, Tau)
gs_offset <- function(par, dat) {
  dv <- t(par$Delta)[dat$cv, , drop = FALSE]
  if (!is.null(par$b)) dv <- dv + par$b[dat$cj, , drop = FALSE]
  dv
}

# ---- latent quantities: one Gibbs sweep ------------------------------------------------

gs_sweep <- function(st, par, dat, n_table_sweeps = 3L) {
  Pm1 <- dat$P - 1L
  dv  <- gs_offset(par, dat)                               # N x (P-1) venue (and booth) offsets

  # 1. tables
  st$y <- .Call("table_swap_sweeps", st$y, log(gs_softmax(st$eta_jk)), dat$start,
                as.integer(n_table_sweeps))

  # 2. cell effects
  st$eta_jk <- gs_ess(st$eta_jk, st$eta_k[dat$ck, , drop = FALSE] + dv, chol(par$Omega),
                      function(e) gs_ll_cell(e, st$y, dat$cn))

  # 3. SA1 effects, conjugate given the cell effects
  Si <- solve(par$Sigma); Oi <- solve(par$Omega)
  S  <- rowsum(st$eta_jk - dv, dat$ck, reorder = TRUE)
  Sk <- matrix(0, dat$K, Pm1); Sk[as.integer(rownames(S)), ] <- S
  rhs <- par$g %*% Si + Sk %*% Oi
  for (m in unique(dat$m_k)) {
    idx <- which(dat$m_k == m)
    C <- solve(Si + m * Oi); C <- (C + t(C)) / 2
    st$eta_k[idx, ] <- rhs[idx, , drop = FALSE] %*% C +
      matrix(rnorm(length(idx) * Pm1), length(idx), Pm1) %*% chol(C)
  }

  # 4. SA1 effects again, holding xi fixed
  xi <- st$eta_jk - st$eta_k[dat$ck, , drop = FALSE]       # includes the venue offset
  st$eta_k <- gs_ess(st$eta_k, par$g, chol(par$Sigma), function(e) {
    out <- numeric(dat$K)
    s <- rowsum(gs_ll_cell(e[dat$ck, , drop = FALSE] + xi, st$y, dat$cn), dat$ck, reorder = TRUE)
    out[as.integer(rownames(s))] <- s[, 1]
    out
  })
  st$eta_jk <- st$eta_k[dat$ck, , drop = FALSE] + xi
  st
}

# ---- parameters ------------------------------------------------------------------------

# log inverse-Wishart density of c * S relative to S (terms that depend on c only)
gs_liw_scale <- function(lc, S, nu0, S0) {
  d <- nrow(S)
  -(nu0 + d + 1) / 2 * d * lc - 0.5 * sum(diag(S0 %*% solve(S))) * (exp(-lc) - 1)
}

gs_update_par <- function(st, par, dat, prior, tune) {
  Pm1 <- dat$P - 1L; Z <- dat$Z; nsc <- Pm1 * (Pm1 + 1) / 2
  ll  <- function(e) sum(gs_ll_cell(e, st$y, dat$cn))
  acc <- c(sigma = 0, omega = 0, delta = 0, b = 0, tau = 0)

  # B | eta_k, Sigma. Flat prior, except rows listed in dat$pen (e.g. spatial basis columns),
  # which have B[q, ] ~ N(0, Sigma / lambda) with lambda ~ Gamma(1, 1)
  pen <- dat$pen; np <- length(pen)
  Lam <- numeric(ncol(Z)); if (np) Lam[pen] <- par$lambda
  ZtZi <- solve(crossprod(Z) + diag(Lam, ncol(Z)))
  par$B <- ZtZi %*% crossprod(Z, st$eta_k) +
    t(chol(ZtZi)) %*% matrix(rnorm(ncol(Z) * Pm1), ncol(Z), Pm1) %*% chol(par$Sigma)
  par$g <- Z %*% par$B

  # Sigma | eta_k, B
  R <- st$eta_k - par$g
  BtB <- if (np) crossprod(par$B[pen, , drop = FALSE]) else matrix(0, Pm1, Pm1)
  par$Sigma <- gs_riwish(prior$nu0 + dat$K + np, prior$S0_sigma + crossprod(R) + par$lambda * BtB)
  # the penalised coefficients' prior scales with Sigma, so it enters the rescaling move below
  pen_scale <- function(lc) if (np) -(np * Pm1 / 2) * lc -
    0.5 * par$lambda * sum(diag(solve(par$Sigma, BtB))) * (exp(-lc) - 1) else 0

  # rescale Sigma with the standardised SA1 effects held fixed
  lc <- rnorm(1, 0, tune[["sigma"]])
  ek <- par$g + exp(lc / 2) * R
  ejk <- st$eta_jk + (ek - st$eta_k)[dat$ck, , drop = FALSE]
  if (log(runif(1)) < ll(ejk) - ll(st$eta_jk) + gs_liw_scale(lc, par$Sigma, prior$nu0, prior$S0_sigma) + pen_scale(lc) + nsc * lc) {
    st$eta_k <- ek; st$eta_jk <- ejk; par$Sigma <- exp(lc) * par$Sigma; acc[["sigma"]] <- 1
  }
  if (np) par$lambda <- rgamma(1, 1 + np * Pm1 / 2, 1 + 0.5 * sum(diag(solve(par$Sigma, BtB))))

  # delta | eta_jk, eta_k, Omega (ordinary venues are the reference). Flat prior unless
  # prior$delta_sd is supplied: then Delta[p, v] ~ N(delta_mean[p, v], delta_sd[p, v]^2)
  # independently, with delta_sd = Inf leaving that element flat.
  D <- st$eta_jk - st$eta_k[dat$ck, , drop = FALSE]
  if (!is.null(par$b)) D <- D - par$b[dat$cj, , drop = FALSE]
  U <- chol(par$Omega)
  for (v in 2:dat$nv) {
    iv <- which(dat$cv == v)
    p0 <- if (is.null(prior$delta_sd)) numeric(Pm1) else 1 / prior$delta_sd[, v]^2   # prior precisions
    if (all(p0 == 0)) {
      par$Delta[, v] <- colMeans(D[iv, , drop = FALSE]) + as.vector(rnorm(Pm1) %*% U) / sqrt(length(iv))
    } else {
      m0 <- prior$delta_mean[, v]
      Oi <- solve(par$Omega)
      C  <- solve(length(iv) * Oi + diag(p0, Pm1)); C <- (C + t(C)) / 2
      par$Delta[, v] <- as.vector(C %*% (Oi %*% colSums(D[iv, , drop = FALSE]) + p0 * m0)) +
        as.vector(rnorm(Pm1) %*% chol(C))
    }
    # shift the offset and that venue's cells together
    sh <- rnorm(Pm1, 0, tune[["delta"]])
    ejk <- st$eta_jk; ejk[iv, ] <- sweep(ejk[iv, , drop = FALSE], 2, sh, "+")
    lpr <- if (any(p0 > 0)) {
      f <- p0 > 0
      -0.5 * sum(p0[f] * ((par$Delta[f, v] + sh[f] - prior$delta_mean[f, v])^2 -
                          (par$Delta[f, v] - prior$delta_mean[f, v])^2))
    } else 0
    if (log(runif(1)) < lpr +
                        sum(gs_ll_cell(ejk[iv, , drop = FALSE], st$y[iv, , drop = FALSE], dat$cn[iv])) -
                        sum(gs_ll_cell(st$eta_jk[iv, , drop = FALSE], st$y[iv, , drop = FALSE], dat$cn[iv]))) {
      st$eta_jk <- ejk; par$Delta[, v] <- par$Delta[, v] + sh; acc[["delta"]] <- acc[["delta"]] + 1 / (dat$nv - 1)
    }
  }

  # booth effects b_j ~ N(0, Tau)
  if (!is.null(par$Tau)) {
    Oi <- solve(par$Omega); Ti <- solve(par$Tau)
    Rb <- st$eta_jk - st$eta_k[dat$ck, , drop = FALSE] - t(par$Delta)[dat$cv, , drop = FALSE]
    S  <- rowsum(Rb, dat$cj, reorder = TRUE)
    mj <- diff(dat$start)
    # b_j | cells of booth j (conjugate)
    for (j in dat$bfree) {
      C <- solve(Ti + mj[j] * Oi); C <- (C + t(C)) / 2
      par$b[j, ] <- as.vector(C %*% Oi %*% S[j, ]) + as.vector(rnorm(Pm1) %*% chol(C))
    }
    # shift each booth effect and that booth's cells together (booths are independent here)
    sh <- matrix(0, dat$J, Pm1)
    sh[dat$bfree, ] <- rnorm(length(dat$bfree) * Pm1, 0, tune[["b"]])
    ejk <- st$eta_jk + sh[dat$cj, , drop = FALSE]
    dl  <- rowsum(gs_ll_cell(ejk, st$y, dat$cn) - gs_ll_cell(st$eta_jk, st$y, dat$cn), dat$cj, reorder = TRUE)[, 1]
    bn  <- par$b + sh
    lp  <- -0.5 * (rowSums((bn %*% Ti) * bn) - rowSums((par$b %*% Ti) * par$b))
    ok  <- log(runif(dat$J)) < dl + lp
    ok[-dat$bfree] <- FALSE
    par$b[ok, ] <- bn[ok, ]
    st$eta_jk <- st$eta_jk + (sh * ok)[dat$cj, , drop = FALSE]
    acc[["b"]] <- mean(ok[dat$bfree])

    # Tau | b, then rescale Tau with the standardised booth effects held fixed
    Bf <- par$b[dat$bfree, , drop = FALSE]
    par$Tau <- gs_riwish(prior$nu0 + nrow(Bf), prior$S0_tau + crossprod(Bf))
    lc  <- rnorm(1, 0, tune[["tau"]])
    bn  <- exp(lc / 2) * par$b
    ejk <- st$eta_jk + (bn - par$b)[dat$cj, , drop = FALSE]
    if (log(runif(1)) < ll(ejk) - ll(st$eta_jk) + gs_liw_scale(lc, par$Tau, prior$nu0, prior$S0_tau) + nsc * lc) {
      st$eta_jk <- ejk; par$b <- bn; par$Tau <- exp(lc) * par$Tau; acc[["tau"]] <- 1
    }
  }

  # Omega | xi
  dv <- gs_offset(par, dat)
  X  <- st$eta_jk - st$eta_k[dat$ck, , drop = FALSE] - dv
  par$Omega <- gs_riwish(prior$nu0 + dat$N, prior$S0_omega + crossprod(X))

  # rescale Omega with the standardised cell effects held fixed
  lc <- rnorm(1, 0, tune[["omega"]])
  ejk <- st$eta_k[dat$ck, , drop = FALSE] + dv + exp(lc / 2) * X
  if (log(runif(1)) < ll(ejk) - ll(st$eta_jk) + gs_liw_scale(lc, par$Omega, prior$nu0, prior$S0_omega) + nsc * lc) {
    st$eta_jk <- ejk; par$Omega <- exp(lc) * par$Omega; acc[["omega"]] <- 1
  }
  list(st = st, par = par, acc = acc)
}

# ---- sampler ---------------------------------------------------------------------------

gibbs_sa1 <- function(dat, n_iter = 6000L, n_warmup = 2000L, thin = 5L,
                      prior = list(nu0 = NULL, sd_sigma = 0.5, sd_omega = 0.5),
                      n_table_sweeps = 3L, init_table_sweeps = 50L, verbose = 500L,
                      init_scale = 1,     # multiplies the starting SDs of Sigma and Omega (overdispersed chains)
                      booth_effect = FALSE) {   # add b_j ~ N(0, Tau) to every cell of booth j
  gs_load_so()
  Pm1 <- dat$P - 1L
  # inverse-Wishart priors with mean sd^2 * I and the fewest degrees of freedom that give a finite mean
  if (is.null(prior$nu0)) prior$nu0 <- Pm1 + 2
  prior$S0_sigma <- diag(prior$sd_sigma^2 * (prior$nu0 - Pm1 - 1), Pm1)
  prior$S0_omega <- diag(prior$sd_omega^2 * (prior$nu0 - Pm1 - 1), Pm1)
  if (is.null(prior$sd_tau)) prior$sd_tau <- 0.3
  prior$S0_tau <- diag(prior$sd_tau^2 * (prior$nu0 - Pm1 - 1), Pm1)
  if (!is.null(prior$delta_sd))
    stopifnot(identical(dim(prior$delta_sd), c(Pm1, dat$nv)), identical(dim(prior$delta_mean), c(Pm1, dat$nv)),
              all(prior$delta_sd > 0), all(is.finite(prior$delta_mean[is.finite(prior$delta_sd)])))

  # start the SA1 effects at the proportional reverse allocation estimate
  Bm <- matrix(0, dat$K, dat$J); Bm[cbind(dat$ck, dat$cj)] <- dat$cn / dat$n_k[dat$ck]
  prae <- Bm %*% (dat$V / rowSums(dat$V)); prae <- (prae + 1e-3) / rowSums(prae + 1e-3)
  eta0 <- unname(log(prae[, -dat$P, drop = FALSE] / prae[, dat$P]))
  B0 <- solve(crossprod(dat$Z), crossprod(dat$Z, eta0))
  par <- list(B = B0, g = dat$Z %*% B0, Sigma = diag((init_scale * prior$sd_sigma)^2, Pm1),
              Omega = diag((init_scale * prior$sd_omega)^2, Pm1), Delta = matrix(0, Pm1, dat$nv))
  if (booth_effect) { par$b <- matrix(0, dat$J, Pm1); par$Tau <- diag(prior$sd_tau^2, Pm1) }
  par$lambda <- 1
  st <- list(eta_k = eta0, eta_jk = eta0[dat$ck, , drop = FALSE], y = gs_init_tables(dat))
  st$y <- .Call("table_swap_sweeps", st$y, log(gs_softmax(st$eta_jk)), dat$start,
                as.integer(init_table_sweeps))

  tune <- c(sigma = 0.1, omega = 0.02, delta = 0.02, b = 0.02, tau = 0.2)
  keep <- seq(n_warmup + thin, n_iter, by = thin); nk <- length(keep)
  dn <- list(NULL, dat$sa1, dat$parties)
  lambda_trace <- numeric(n_iter)
  out <- list(
    realised = array(NA_real_, c(nk, dat$K, dat$P), dimnames = dn),
    latent   = array(NA_real_, c(nk, dat$K, dat$P), dimnames = dn),
    Sigma = array(NA_real_, c(nk, Pm1, Pm1)), Omega = array(NA_real_, c(nk, Pm1, Pm1)),
    Delta = array(NA_real_, c(nk, Pm1, dat$nv)), B = array(NA_real_, c(nk, ncol(dat$Z), Pm1)))
  trace <- matrix(NA_real_, n_iter, 2, dimnames = list(NULL, c("sigma_sd", "omega_sd")))
  acc_sum <- c(sigma = 0, omega = 0, delta = 0, b = 0, tau = 0)
  if (booth_effect) {
    out$Tau <- array(NA_real_, c(nk, Pm1, Pm1)); out$b <- array(NA_real_, c(nk, dat$J, Pm1))
  }

  for (t in seq_len(n_iter)) {
    st <- gs_sweep(st, par, dat, n_table_sweeps)
    u  <- gs_update_par(st, par, dat, prior, tune)
    st <- u$st; par <- u$par
    if (t <= n_warmup) tune <- tune * exp(0.05 * (u$acc - 0.3)) else acc_sum <- acc_sum + u$acc
    trace[t, ] <- c(sqrt(mean(diag(par$Sigma))), sqrt(mean(diag(par$Omega))))
    lambda_trace[t] <- par$lambda
    i <- match(t, keep)
    if (!is.na(i)) {
      yk <- matrix(0, dat$K, dat$P); r <- rowsum(st$y, dat$ck, reorder = TRUE)
      yk[as.integer(rownames(r)), ] <- r
      out$realised[i, , ] <- yk / dat$n_k
      out$latent[i, , ]   <- gs_softmax(st$eta_k)
      out$Sigma[i, , ] <- par$Sigma; out$Omega[i, , ] <- par$Omega
      out$Delta[i, , ] <- par$Delta; out$B[i, , ] <- par$B
      if (booth_effect) { out$Tau[i, , ] <- par$Tau; out$b[i, , ] <- par$b }
    }
    if (verbose && t %% verbose == 0L)
      cat(sprintf("%s iter %5d  RMS SD: Sigma %.3f  Omega %.3f\n", format(Sys.time(), "%H:%M:%S"), t,
                  trace[t, 1], trace[t, 2]))
  }
  c(out, list(lambda = lambda_trace, trace = trace, accept = acc_sum / max(1, n_iter - n_warmup), tune = tune, prior = prior,
              n_iter = n_iter, n_warmup = n_warmup, thin = thin, state = st, par = par))
}
