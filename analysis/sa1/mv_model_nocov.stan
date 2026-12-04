// mv_model_nocov.stan
//
// Multivariate hierarchical model for all-party SA1 vote shares,
// with NO SA1-level covariates.
//
// Level 1 (SA1, no covariates — global intercept only):
//   Eta_k[k]  ~ multi_normal(mu, Sigma)
//   Theta_k    = softmax([Eta_k[k], 0])
//
// Level 2 (cell, polling place × SA1):
//   Eta_jk[n] ~ multi_normal(Eta_k[k] + delta_v, Omega)
//
// Level 3 (observed booth counts):
//   pi_j       = sum_{active k} w_{jk} * softmax([Eta_jk[n], 0])
//   V[j]      ~ multinomial(pi_j)
//
// eta_k is built up entirely from the booth data through the allocation
// matrix — no covariate surface.  mu is a global (P-1)-vector of
// log-odds intercepts (vs informal).
//
// Both levels non-centred to avoid funnel geometry.
// Sparse A_raw: only N_active active (j,k) pairs passed.
// Reference party: party P (informal) fixed at log-odds = 0.

data {

  int<lower=1> J;               // polling places
  int<lower=1> K;               // SA1s
  int<lower=1> P;               // parties (including informal reference)
  int<lower=1> N_active;        // active (j,k) pairs
  int<lower=1> n_venue_types;

  // Sparse allocation
  array[N_active] int<lower=1,upper=J> active_j;
  array[N_active] int<lower=1,upper=K> active_k;
  vector<lower=0>[N_active] A_jk;

  // Observed counts
  array[J, P] int<lower=0> V;
  array[J] int<lower=1>    n_j;
  array[J] int<lower=1,upper=4> venue_type;

  // SA1 totals (for weighted division aggregate in generated quantities)
  array[K] int<lower=0> n_k;

  // Prior scales
  real<lower=0> sigma_mu;      // normal prior on global intercepts mu
  real<lower=0> sigma_Sigma;   // half-normal prior on sigma_tau (SA1 SD)
  real<lower=0> sigma_Omega;   // half-normal prior on omega_tau (cell SD)
  real<lower=0> sigma_delta;   // normal prior on venue offsets
}

transformed data {

  vector<lower=0>[N_active] w_jk;
  array[N_active] int<lower=1> v_n;
  for (n in 1:N_active) {
    w_jk[n] = A_jk[n] / n_j[active_j[n]];
    v_n[n]  = venue_type[active_j[n]];
  }
}

parameters {

  // Level 1
  vector[P-1]               mu;          // global log-odds intercepts per party
  matrix[K, P-1]            z_k;         // non-centred SA1 residuals
  cholesky_factor_corr[P-1] L_Sigma;
  vector<lower=0>[P-1]      sigma_tau;

  // Level 2
  matrix[N_active, P-1]     z_n;         // non-centred cell residuals
  cholesky_factor_corr[P-1] L_Omega;
  vector<lower=0>[P-1]      omega_tau;

  // Venue offsets (ordinary = type 1 = 0)
  matrix[P-1, n_venue_types - 1] Delta_free;
}

transformed parameters {

  // Full venue offset matrix: column 1 = 0 (ordinary reference)
  matrix[P-1, n_venue_types] Delta;
  Delta[, 1] = rep_vector(0.0, P-1);
  if (n_venue_types > 1)
    Delta[, 2:n_venue_types] = Delta_free;

  // SA1-level log-odds: non-centred around global intercept mu
  // Eta_k[k] = mu' + (L_Sig * z_k[k])'
  matrix[P-1, P-1] L_Sig = diag_pre_multiply(sigma_tau, L_Sigma);
  matrix[K, P-1] Eta_k;
  for (k in 1:K)
    Eta_k[k] = mu' + (L_Sig * to_vector(z_k[k]))';

  // Cell-level log-odds: non-centred
  // Eta_jk[n] = Eta_k[k] + Delta[, v]' + (L_Om * z_n[n])'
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

  // Priors — Level 1
  mu        ~ normal(0, sigma_mu);
  to_vector(z_k)    ~ std_normal();
  L_Sigma           ~ lkj_corr_cholesky(2.0);
  sigma_tau         ~ normal(0, sigma_Sigma);

  // Priors — Level 2
  to_vector(z_n)    ~ std_normal();
  L_Omega           ~ lkj_corr_cholesky(2.0);
  omega_tau         ~ normal(0, sigma_Omega);

  // Venue offsets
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
