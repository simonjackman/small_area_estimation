# r
library(cmdstanr)
library(posterior)
library(here)
library(tidyverse)

# Compile conditional Stan model (adjust path if needed)
stan_file <- here::here("analysis/sa1/ecological_inference_conditional.stan")
mod <- cmdstan_model(stan_file)

# Stable softmax and theta_tilde computation
compute_theta_tilde <- function(Theta, delta) {
  K <- nrow(Theta); P <- ncol(Theta); T <- nrow(delta)
  theta_tilde <- array(0, dim = c(K, T, P))
  logTheta <- log(Theta)
  for (k in 1:K) {
    for (t in 1:T) {
      v <- logTheta[k, ] + delta[t, ]
      v <- v - max(v)
      ev <- exp(v)
      theta_tilde[k, t, ] <- ev / sum(ev)
    }
  }
  theta_tilde
}

# Per-polling-place allocation (exact equality per j)
allocate_V <- function(V, W, theta_tilde, pp_type) {
  J <- nrow(V); K <- ncol(W); P <- ncol(V)
  V_alloc <- array(0L, dim = c(J, K, P))
  for (j in 1:J) {
    t <- pp_type[j]
    for (p in 1:P) {
      size <- V[j, p]
      if (size == 0L) next
      probs <- W[j, ] * theta_tilde[, t, p]
      s <- sum(probs)
      if (s == 0) probs <- rep(1 / K, K) else probs <- probs / s
      V_alloc[j, , p] <- as.integer(rmultinom(1, size = size, prob = probs)[, 1])
    }
  }
  V_alloc
}

# Aggregate allocations to C[k,t,p] and compute n_kt
aggregate_C_nkt <- function(V_alloc, pp_type, K, T, P) {
  C <- array(0L, dim = c(K, T, P))
  J <- dim(V_alloc)[1]
  for (j in seq_len(J)) {
    for (t in seq_len(T)) {
      mat_j <- matrix(V_alloc[j, , ], nrow = K, ncol = P)
      C[, t, ] <- C[, t, ] + mat_j
    }
  }
  n_kt <- matrix(0L, nrow = K, ncol = T)
  for (k in seq_len(K)) {
    for (t in seq_len(T)) {
      n_kt[k, t] <- sum(C[k, t, ])
    }
  }
  list(C = C, n_kt = n_kt)
}

# Run Stan conditional model and return posterior means for Theta, delta
stan_update_conditional <- function(mod, C, n_kt, alpha, sigma_delta,
                                    iter_warmup = 200, iter_sampling = 400, chains = 1, init = NULL) {
  K <- dim(C)[1]; T <- dim(C)[2]; P <- dim(C)[3]
  if (length(alpha) == 1) alpha <- rep(alpha, P)
  if (length(alpha) != P) stop("alpha must have length P; got length ", length(alpha), " (P = ", P, ")")
  if (!all(dim(n_kt) == c(K, T))) stop("n_kt must be a K x T matrix")
  data <- list(
    K = as.integer(K),
    T = as.integer(T),
    P = as.integer(P),
    C = C,
    n_kt = n_kt,
    alpha = as.numeric(alpha),
    sigma_delta = as.numeric(sigma_delta)
  )
  fit <- mod$sample(data = data, chains = chains,
                    iter_warmup = iter_warmup, iter_sampling = iter_sampling,
                    refresh = 0, init = init)
  s <- fit$summary(variables = c("Theta", "delta"))
  K <- dim(C)[1]; T <- dim(C)[2]; P <- dim(C)[3]
  Theta_mean <- matrix(0, nrow = K, ncol = P)
  delta_mean <- matrix(0, nrow = T, ncol = P)
  for (i in seq_len(nrow(s))) {
    nm <- s$variable[i]
    if (grepl("^Theta\\[", nm)) {
      idx <- as.integer(strsplit(sub("^Theta\\[(.*)\\]$", "\\1", nm), ",")[[1]])
      Theta_mean[idx[1], idx[2]] <- s$mean[i]
    } else if (grepl("^delta\\[", nm)) {
      idx <- as.integer(strsplit(sub("^delta\\[(.*)\\]$", "\\1", nm), ",")[[1]])
      delta_mean[idx[1], idx[2]] <- s$mean[i]
    }
  }
  list(fit = fit, Theta_mean = Theta_mean, delta_mean = delta_mean)
}

# Gibbs driver
gibbs_driver <- function(V, W, pp_type, mod, alpha, sigma_delta,
                         n_iter = 2000, burnin = 500, thin = 1,
                         stan_warmup = 100, stan_sampling = 200, save_fits = FALSE) {
  J <- nrow(V); K <- ncol(W); P <- ncol(V)
  T <- max(pp_type)
  # init: uniform Theta, zero delta (delta[1,] = 0 constraint expected in Stan)
  Theta <- matrix(1 / P, nrow = K, ncol = P)
  delta <- matrix(0, nrow = T, ncol = P)
  samples <- list(Theta = list(), delta = list(), fits = list())
  it_saved <- 0
  for (it in 1:n_iter) {
    theta_tilde <- compute_theta_tilde(Theta, delta)
    V_alloc <- allocate_V(V, W, theta_tilde, pp_type)
    agg <- aggregate_C_nkt(V_alloc, pp_type, K, T, P)
    stan_res <- stan_update_conditional(mod, agg$C, agg$n_kt, alpha, sigma_delta,
                                       iter_warmup = stan_warmup, iter_sampling = stan_sampling)
    Theta <- stan_res$Theta_mean
    delta <- stan_res$delta_mean
    if (it > burnin && ((it - burnin) %% thin == 0)) {
      it_saved <- it_saved + 1
      samples$Theta[[it_saved]] <- Theta
      samples$delta[[it_saved]] <- delta
      if (save_fits) samples$fits[[it_saved]] <- stan_res$fit
    }
  }
  list(samples = samples, final_alloc = V_alloc, final_C = agg$C)
}


load(here("data/t_wentworth_mat_adjusted.RData"), verbose = TRUE)
A_star <- res$A_star
A_star[A_star < .Machine$double.eps] <- 0

pp_names <- rownames(A_star)
pp_type  <- case_when(
  str_detect(pp_names, regex("PPVC",    ignore_case = TRUE)) ~ 2L,
  str_detect(pp_names, regex("Postal",  ignore_case = TRUE)) ~ 3L,
  str_detect(pp_names, regex("Absent",  ignore_case = TRUE)) ~ 4L,
  .default = 1L
)

cat("Polling place type counts:\n")
print(table(pp_type))
cat("\nTypes assigned:\n")
print(data.frame(pp = pp_names, type = pp_type) |> filter(type > 1))

W <- A_star/rowSums(A_star)

gibbs_driver(V = V_counts, W = W, pp_type = pp_type, mod = mod,
             alpha = 1, sigma_delta = 1,
             n_iter = 2000, burnin = 500, thin = 10,
             stan_warmup = 100, stan_sampling = 200,
             save_fits = FALSE)
