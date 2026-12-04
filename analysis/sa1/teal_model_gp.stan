// teal_model_gp.stan
//
// Teal vote share model with additive HSGP prediction surface.
//
// Level 1 (SA1):
//   alpha_k  = intercept + f1(x1_k) + f2(x2_k) + f3(x3_k) + f4(x4_k) + sigma * zeta_k
//   f_d      ~ GP(0, k_matern32(alpha_d, rho_d))   [one independent GP per covariate]
//   logit(theta_k) = alpha_k
//
// Level 2 (cell):
//   alpha_jk ~ N(alpha_k + delta_v, omega^2)
//   theta_jk  = inv_logit(alpha_jk)
//
// Level 3 (observed booth counts):
//   theta_j  = sum_{active k} w_{jk} * theta_jk
//   y_j      ~ Binomial(n_j, theta_j)
//
// The additive GP is approximated via the Hilbert Space GP (HSGP) method
// (Solin & Sarkka 2020; Riutort-Mayol et al. 2023). Each 1D GP f_d is
// approximated with M Laplacian eigenfunctions on [-L, L]:
//
//   phi_m(x) = 1/sqrt(L) * sin(m * pi * (x + L) / (2L))
//   f_d(x)   = sum_{m=1}^M phi_m(x) * c_{dm}
//   c_{dm}   ~ N(0, S_d(omega_m))   omega_m = m*pi/(2L)
//
// Non-centred: c_{dm} = sqrt(S_d(omega_m)) * z_{dm},  z_{dm} ~ N(0,1)
//
// Covariates must be scaled/centred before passing. L should comfortably
// exceed the covariate range (default L=5 for standardised inputs).

functions {

  // Matern 3/2 spectral density (1D)
  real spd_matern32(real alpha, real rho, real omega) {
    real lambda = sqrt(3.0) / rho;
    return 4.0 * alpha^2 * lambda^3 / (lambda^2 + omega^2)^2;
  }

  // HSGP basis matrix: K x M for a single covariate vector x on [-L, L]
  matrix hsgp_basis(vector x, int M, real L) {
    int K = rows(x);
    matrix[K, M] PHI;
    for (m in 1:M)
      PHI[, m] = sin(m * pi() * (x + L) / (2.0 * L)) / sqrt(L);
    return PHI;
  }

}

data {

  int<lower=1> J;
  int<lower=1> K;
  int<lower=1> D;              // number of covariates (no intercept)
  int<lower=1> N_active;
  int<lower=1> n_venue_types;

  // Covariates (scaled/centred, no intercept column)
  matrix[K, D] X_cov;

  // HSGP settings
  int<lower=1>   M;            // basis functions per covariate (e.g. 10)
  real<lower=0>  L_gp;        // domain boundary (e.g. 5 for standardised inputs)

  // Sparse allocation
  array[N_active] int<lower=1,upper=J> active_j;
  array[N_active] int<lower=1,upper=K> active_k;
  vector<lower=0>[N_active] A_jk;

  // Observed counts
  array[J] int<lower=0> y_teal;
  array[J] int<lower=1> n_j;
  array[J] int<lower=1,upper=4> venue_type;

  // SA1 totals (for division summary)
  array[K] int<lower=0> n_k;

  // Prior scales
  real<lower=0> sigma_sigma;
  real<lower=0> sigma_omega;
  real<lower=0> sigma_delta;
}

transformed data {

  // Precompute normalised weights and venue type per active pair
  vector<lower=0>[N_active] w_jk;
  array[N_active] int<lower=1> v_n;
  for (n in 1:N_active) {
    w_jk[n] = A_jk[n] / n_j[active_j[n]];
    v_n[n]  = venue_type[active_j[n]];
  }

  // HSGP basis matrices: one per covariate
  array[D] matrix[K, M] PHI;
  for (d in 1:D)
    PHI[d] = hsgp_basis(X_cov[, d], M, L_gp);

  // HSGP eigenfrequencies (shared across covariates)
  vector[M] omega_m;
  for (m in 1:M)
    omega_m[m] = m * pi() / (2.0 * L_gp);

}

parameters {

  // GP mean (global intercept)
  real intercept;

  // GP hyperparameters per covariate
  vector<lower=0>[D] alpha_gp;   // amplitude
  vector<lower=0>[D] rho_gp;     // length-scale

  // Non-centred GP basis coefficients: z_{dm} ~ N(0,1)
  array[D] vector[M] z_gp;

  // SA1-level residual (variation beyond GP surface)
  real<lower=0> sigma;
  vector[K]     zeta_k;           // non-centred

  // Cell-level noise
  real<lower=0>   omega;
  vector[N_active] z_n;           // non-centred

  // Venue offsets (ordinary = type 1 = reference)
  vector[n_venue_types - 1] delta_free;

}

transformed parameters {

  // ---- Venue offsets ----------------------------------------
  vector[n_venue_types] delta;
  delta[1] = 0.0;
  if (n_venue_types > 1)
    delta[2:n_venue_types] = delta_free;

  // ---- SA1-level log-odds via additive GP -------------------
  vector[K] alpha_k = rep_vector(intercept, K);

  for (d in 1:D) {
    // Spectral weights for this covariate: sqrt(S_d(omega_m))
    vector[M] sqrt_spd;
    for (m in 1:M)
      sqrt_spd[m] = sqrt(spd_matern32(alpha_gp[d], rho_gp[d], omega_m[m]));

    // GP contribution: PHI_d * (sqrt_spd .* z_d)
    alpha_k += PHI[d] * (sqrt_spd .* z_gp[d]);
  }

  // SA1-level residual
  alpha_k += sigma * zeta_k;

  // ---- Cell-level log-odds ----------------------------------
  vector[N_active] alpha_jk;
  for (n in 1:N_active)
    alpha_jk[n] = alpha_k[active_k[n]] + delta[v_n[n]] + omega * z_n[n];

  // ---- Booth-level Teal share (weighted mixture) ------------
  vector[J] theta_j = rep_vector(0.0, J);
  for (n in 1:N_active)
    theta_j[active_j[n]] += w_jk[n] * inv_logit(alpha_jk[n]);

}

model {

  // ---- GP hyperpriors ---------------------------------------
  intercept  ~ normal(0, 2);
  alpha_gp   ~ normal(0, 1);
  rho_gp     ~ normal(0, 2);     // with scaled inputs, expect rho ~ 0.5-2

  // Non-centred GP coefficients
  for (d in 1:D)
    z_gp[d] ~ std_normal();

  // ---- Residual and cell priors -----------------------------
  sigma      ~ normal(0, sigma_sigma);
  zeta_k     ~ std_normal();
  omega      ~ normal(0, sigma_omega);
  z_n        ~ std_normal();
  delta_free ~ normal(0, sigma_delta);

  // ---- Binomial likelihood ----------------------------------
  y_teal ~ binomial(n_j, theta_j);

}

generated quantities {

  // SA1-level Teal share
  vector[K] theta_k = inv_logit(alpha_k);

  // Additive GP contributions per covariate (for partial effect plots)
  matrix[K, D] f_d;
  for (d in 1:D) {
    vector[M] sqrt_spd;
    for (m in 1:M)
      sqrt_spd[m] = sqrt(spd_matern32(alpha_gp[d], rho_gp[d], omega_m[m]));
    f_d[, d] = PHI[d] * (sqrt_spd .* z_gp[d]);
  }

  // Division-wide Teal share
  real theta_division;
  {
    real num = 0.0; real den = 0.0;
    for (k in 1:K) { num += n_k[k] * theta_k[k]; den += n_k[k]; }
    theta_division = num / den;
  }

  // Posterior predictive
  array[J] int y_rep;
  for (j in 1:J)
    y_rep[j] = binomial_rng(n_j[j], theta_j[j]);

}
