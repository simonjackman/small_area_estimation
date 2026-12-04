library(cmdstanr)
library(here)
library(tidyverse)
library(posterior)
library(loo)

load(here("data/t_wentworth_mat_adjusted.RData"), verbose = TRUE)

A_star <- res$A_star
A_star[A_star < .Machine$double.eps] <- 0

# --- Polling place types -----------------------------------------------
# 1 = Ordinary  (baseline)
# 2 = PPVC
# 3 = Postal
# 4 = Absent
#
# Assign by matching row names of A_star / V_counts.
# Adjust the pattern matching if your row names differ.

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

# --- Sparse A ----------------------------------------------------------
sp    <- Matrix::Matrix(A_star, sparse = TRUE)
sp_t  <- Matrix::summary(sp)
row_A <- sp_t$i
col_A <- sp_t$j
val_A <- sp_t$x

n_j <- as.integer(rowSums(A_star))
J   <- nrow(A_star)
K   <- ncol(A_star)
P   <- ncol(V_counts)
T   <- 4L

# --- Priors ------------------------------------------------------------
kappa       <- 1
alpha_prior <- kappa * colSums(V_counts) / sum(V_counts)

# sigma_delta: prior SD for type intercept shifts on log-odds scale.
# 1.0 allows substantial shifts (~2x odds ratio) while weakly regularising.
sigma_delta <- 1.0

stan_data <- list(
  J           = J,
  K           = K,
  P           = P,
  N_nz        = length(val_A),
  T           = T,
  row_A       = row_A,
  col_A       = col_A,
  val_A       = val_A,
  pp_type     = pp_type,
  n_j         = n_j,
  V           = V_counts,
  alpha       = alpha_prior,
  sigma_delta = sigma_delta
)

# --- Compile -----------------------------------------------------------
mod <- cmdstan_model(here("analysis/sa1/ecological_inference.stan"))

# --- Initial values ----------------------------------------------------
init_fn <- function() {
  list(
    Theta     = replicate(K, alpha_prior / sum(alpha_prior), simplify = FALSE),
    delta_raw = matrix(0.0, nrow = T - 1, ncol = P - 1)
  )
}

# --- Variational fit ---------------------------------------------------
fit_vb <- mod$variational(
  data    = stan_data,
  seed    = 42,
  iter    = 20000,
  draws   = 1000,
  refresh = 500,
  init    = init_fn
)

# --- Extract Theta -----------------------------------------------------
Theta_draws <- fit_vb$draws("Theta", format = "draws_matrix")
Theta_mean  <- matrix(colMeans(Theta_draws), nrow = K, ncol = P)
Theta_sd    <- matrix(apply(Theta_draws, 2, sd), nrow = K, ncol = P)
colnames(Theta_mean) <- colnames(Theta_sd) <- colnames(V_counts)

# --- Extract delta -----------------------------------------------------
delta_draws <- fit_vb$draws("delta", format = "draws_matrix")
delta_mean  <- matrix(colMeans(delta_draws), nrow = T, ncol = P)
delta_sd    <- matrix(apply(delta_draws, 2, sd), nrow = T, ncol = P)
rownames(delta_mean) <- rownames(delta_sd) <- c("Ordinary","PPVC","Postal","Absent")
colnames(delta_mean) <- colnames(delta_sd) <- colnames(V_counts)

cat("\n--- Polling place type intercept shifts (delta, log-odds scale) ---\n")
cat("Posterior means:\n");  print(round(delta_mean, 3))
cat("Posterior SDs:\n");    print(round(delta_sd,   3))

# --- Sanity checks -----------------------------------------------------
cat("\n--- Theta diagnostics ---\n")
cat("Simplex check (rowSums):\n")
print(summary(rowSums(Theta_mean)))

cat("\nProportion of SA1s with any party > 90%:", mean(apply(Theta_mean, 1, max) > 0.90), "\n")
cat("Proportion of SA1s with INF < 1%:        ", mean(Theta_mean[, "INF"] < 0.01), "\n")

cat("\nPosterior mean vote shares across SA1s:\n")
tab <- rbind(
  min    = apply(Theta_mean, 2, min),
  median = apply(Theta_mean, 2, median),
  max    = apply(Theta_mean, 2, max),
  mean_sd = colMeans(Theta_sd)
) |> round(3)
print(tab)

# --- Forward equation residuals by type --------------------------------
cat("\n--- Forward equation residuals by PP type ---\n")
A_norm     <- sweep(A_star, 1, n_j, "/")
V_norm     <- sweep(V_counts, 1, n_j, "/")
fwd_resid  <- A_norm %*% Theta_mean - V_norm
resid_df   <- data.frame(
  pp        = pp_names,
  type      = c("Ordinary","PPVC","Postal","Absent")[pp_type],
  n_j       = n_j,
  max_abs   = apply(abs(fwd_resid), 1, max)
) |> arrange(desc(max_abs))

print(resid_df, digits = 3)
cat(sprintf("\nOverall max fwd residual: %.4f\n", max(abs(fwd_resid))))

