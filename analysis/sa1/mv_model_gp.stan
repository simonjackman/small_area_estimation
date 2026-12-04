// mv_model_gp.stan
//
// Multivariate hierarchical model with additive HSGP prediction surface.
// Multivariate generalisation of teal_model_gp.stan.
//
// Level 1 (SA1, additive GP surface):
//   Eta_k[k, p] = intercept[p] + sum_d f_{dp}(x_{dk})  +  (L_Sigma * z_k[k])[p]
//   f_{dp} ~ GP(0, k_matern32(alpha_gp[d,p], rho_gp[d]))
//
//   Length-scales rho_gp[d] are shared across parties (same covariate resolution
//   for all parties); amplitudes alpha_gp[d,p] are party-specific.
//
// Level 2 (cell):
//   Eta_jk[n] ~ multi_normal(Eta_k[k] + delta_v, Omega)    (non-centred)
//
// Level 3 (observed counts):
//   pi_j  = sum_{active k} w_{jk} * softmax([Eta_jk[n], 0])
//   V[j] ~ multinomial(pi_j)
//
// HSGP approximation (Solin & Sarkka 2020; Riutort-Mayol et al. 2023):
//   f_{dp}(x) = sum_{m=1}^M phi_m(x) * sqrt(S(omega_m; alpha_{dp}, rho_d)) * z_{dpm}
//   phi_m(x) = sin(m*pi*(x+L)/(2L)) / sqrt(L)  on [-L, L]
//   z_{dpm} ~ N(0, 1)  (non-centred)

functions {

  real spd_matern32(real alpha, real rho, real omega) {
    real lambda = sqrt(3.0) / rho;
    return 4.0 * alpha^2 * lambda^3 / (lambda^2 + omega^2)^2;
  }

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
  int<lower=1> P;
  int<lower=1> D;               // covariates (no intercept; must be scaled/centred)
  int<lower=1> N_active;
  int<lower=1> n_venue_types;

  // Covariates (K x D, scaled/centred, no intercept)
  matrix[K, D] X_cov;

  // HSGP settings
  int<lower=1>  M;              // basis functions per covariate (e.g. 10)
  real<lower=0> L_gp;          // domain boundary (e.g. 5 for standardised inputs)

  // Sparse allocation
  array[N_active] int<lower=1,upper=J> active_j;
  array[N_active] int<lower=1,upper=K> active_k;
  vector<lower=0>[N_active] A_jk;

  // Observed counts
  array[J, P] int<lower=0> V;
  array[J] int<lower=1>    n_j;
  array[J] int<lower=1,upper=4> venue_type;

  // SA1 totals
  array[K] int<lower=0> n_k;

  // Prior scales
  real<lower=0> sigma_Sigma;
  real<lower=0> sigma_Omega;
  real<lower=0> sigma_delta;
}

transformed data {

  vector<lower=0>[N_active] w_jk;
  array[N_active] int<lower=1> v_n;
  for (n in 1:N_active) {
    w_jk[n] = A_jk[n] / n_j[active_j[n]];
    v_n[n]  = venue_type[active_j[n]];
  }

  // HSGP basis matrices: one per covariate, computed once
  array[D] matrix[K, M] PHI;
  for (d in 1:D)
    PHI[d] = hsgp_basis(X_cov[, d], M, L_gp);

  // Eigenfrequencies (shared across covariates and parties)
  vector[M] omega_m;
  for (m in 1:M)
    omega_m[m] = m * pi() / (2.0 * L_gp);
}

parameters {

  // GP Level 1
  vector[P-1]                 intercept;      // global intercept per party
  matrix[D, P-1]              alpha_gp;       // GP amplitude: covariate x party
  vector<lower=0>[D]          rho_gp;         // GP length-scale per covariate (shared across parties)
  array[D] matrix[P-1, M]    z_gp;           // non-centred GP coefficients

  // SA1 residuals
  matrix[K, P-1]            z_k;
  cholesky_factor_corr[P-1] L_Sigma;
  vector<lower=0>[P-1]      sigma_tau;

  // Level 2
  matrix[N_active, P-1]     z_n;
  cholesky_factor_corr[P-1] L_Omega;
  vector<lower=0>[P-1]      omega_tau;

  // Venue offsets
  matrix[P-1, n_venue_types - 1] Delta_free;
}

transformed parameters {

  // Venue offsets
  matrix[P-1, n_venue_types] Delta;
  Delta[, 1] = rep_vector(0.0, P-1);
  if (n_venue_types > 1)
    Delta[, 2:n_venue_types] = Delta_free;

  // SA1-level log-odds via additive GP + residual
  matrix[K, P-1] Eta_k;
  for (p in 1:(P-1))
    Eta_k[, p] = rep_vector(intercept[p], K);

  for (d in 1:D) {
    for (p in 1:(P-1)) {
      vector[M] sqrt_spd;
      for (m in 1:M)
        sqrt_spd[m] = sqrt(spd_matern32(alpha_gp[d, p], rho_gp[d], omega_m[m]));
      Eta_k[, p] += PHI[d] * (sqrt_spd .* to_vector(z_gp[d][p]));
    }
  }

  // Add SA1-level residual
  {
    matrix[P-1, P-1] L_Sig = diag_pre_multiply(sigma_tau, L_Sigma);
    for (k in 1:K)
      Eta_k[k] += (L_Sig * to_vector(z_k[k]))';
  }

  // Cell-level log-odds
  matrix[P-1, P-1] L_Om = diag_pre_multiply(omega_tau, L_Omega);
  matrix[N_active, P-1] Eta_jk;
  for (n in 1:N_active) {
    int k = active_k[n];
    Eta_jk[n] = Eta_k[k] + Delta[, v_n[n]]' + (L_Om * to_vector(z_n[n]))';
  }

  // Booth-level mixing proportions
  array[J] vector[P] pi_j;
  for (j in 1:J) pi_j[j] = rep_vector(0.0, P);
  for (n in 1:N_active) {
    int j = active_j[n];
    vector[P] eta;
    eta[1:(P-1)] = to_vector(Eta_jk[n]);
    eta[P]       = 0.0;
    pi_j[j] += w_jk[n] * softmax(eta);
  }
}

model {

  // GP hyperpriors
  intercept  ~ normal(0, 2);
  to_vector(alpha_gp) ~ normal(0, 1);
  rho_gp     ~ normal(0, 2);
  for (d in 1:D)
    to_vector(z_gp[d]) ~ std_normal();

  // Residual and cell priors
  to_vector(z_k) ~ std_normal();
  L_Sigma        ~ lkj_corr_cholesky(2.0);
  sigma_tau      ~ normal(0, sigma_Sigma);
  to_vector(z_n) ~ std_normal();
  L_Omega        ~ lkj_corr_cholesky(2.0);
  omega_tau      ~ normal(0, sigma_Omega);
  to_vector(Delta_free) ~ normal(0, sigma_delta);

  // Multinomial likelihood
  for (j in 1:J)
    V[j] ~ multinomial(pi_j[j] / sum(pi_j[j]));
}

generated quantities {

  // SA1-level vote shares (K x P)
  matrix[K, P] Theta_k;
  for (k in 1:K) {
    vector[P] eta;
    eta[1:(P-1)] = to_vector(Eta_k[k]);
    eta[P]       = 0.0;
    Theta_k[k]   = to_row_vector(softmax(eta));
  }

  // Per-covariate GP contributions (K x D x P-1 — stored as D matrices of K x P-1)
  // Returned as a single matrix[K, D*(P-1)] for easy extraction in R
  matrix[K, D * (P-1)] f_dp;
  {
    int col_idx = 1;
    for (d in 1:D) {
      for (p in 1:(P-1)) {
        vector[M] sqrt_spd;
        for (m in 1:M)
          sqrt_spd[m] = sqrt(spd_matern32(alpha_gp[d, p], rho_gp[d], omega_m[m]));
        f_dp[, col_idx] = PHI[d] * (sqrt_spd .* to_vector(z_gp[d][p]));
        col_idx += 1;
      }
    }
  }

  // Division-wide vote shares
  vector[P] theta_division = rep_vector(0.0, P);
  {
    int n_total = sum(n_k);
    for (k in 1:K)
      theta_division += n_k[k] * to_vector(Theta_k[k]);
    theta_division /= n_total;
  }

  // Posterior predictive
  array[J, P] int y_rep;
  for (j in 1:J)
    y_rep[j] = multinomial_rng(pi_j[j] / sum(pi_j[j]), n_j[j]);
}
