// teal_model.stan
//
// Scalar hierarchical model for Teal vote shares.
//
// Level 1 (SA1):
//   alpha_k  ~ N(X_k * beta, sigma^2)      logit(theta_k) = alpha_k
//
// Level 2 (cell, polling place x SA1):
//   alpha_jk ~ N(alpha_k + delta_v, omega^2)
//   theta_jk  = inv_logit(alpha_jk)
//
// Level 3 (observed booth counts):
//   theta_j  = sum_{active k} w_{jk} * theta_jk   (weighted mixture)
//   y_j      ~ Binomial(n_j, theta_j)
//
// Non-centred parameterisation throughout to avoid funnel geometry.
// Sparse A_raw: only N_active (j,k) pairs with A_{jk} > 0.

data {

  int<lower=1> J;          // polling places
  int<lower=1> K;          // SA1s
  int<lower=1> Q;          // columns of X (include intercept if desired)
  int<lower=1> N_active;   // active (j,k) pairs
  int<lower=1> n_venue_types;

  // Sparse allocation
  array[N_active] int<lower=1,upper=J> active_j;
  array[N_active] int<lower=1,upper=K> active_k;
  vector<lower=0>[N_active] A_jk;

  // Observed Teal counts and booth totals
  array[J] int<lower=0> y_teal;
  array[J] int<lower=1> n_j;

  // Venue type per booth
  array[J] int<lower=1,upper=4> venue_type;

  // SA1-level covariates (K x Q)
  matrix[K, Q] X;

  // SA1 totals for division-wide summary
  array[K] int<lower=0> n_k;

  // Prior scales
  real<lower=0> sigma_beta;   // normal prior on beta coefficients
  real<lower=0> sigma_sigma;  // half-normal prior on sigma (SA1 SD)
  real<lower=0> sigma_omega;  // half-normal prior on omega (cell SD)
  real<lower=0> sigma_delta;  // normal prior on venue offsets
}

transformed data {

  // Normalised allocation weights and venue type, precomputed per active pair
  vector<lower=0>[N_active] w_jk;
  array[N_active] int<lower=1> v_n;

  for (n in 1:N_active) {
    w_jk[n] = A_jk[n] / n_j[active_j[n]];
    v_n[n]  = venue_type[active_j[n]];
  }
}

parameters {

  // Level 1
  vector[Q]      beta;       // SA1-level regression coefficients
  real<lower=0>  sigma;      // SA1-level SD
  vector[K]      zeta_k;     // non-centred SA1 residuals

  // Level 2
  real<lower=0>  omega;       // cell-level SD
  vector[N_active] z_n;       // non-centred cell residuals

  // Venue offsets (ordinary = type 1 = reference = 0)
  vector[n_venue_types - 1] delta_free;
}

transformed parameters {

  // Venue offset vector (reference venue = 0)
  vector[n_venue_types] delta;
  delta[1] = 0.0;
  if (n_venue_types > 1)
    delta[2:n_venue_types] = delta_free;

  // SA1-level log-odds: alpha_k = X_k * beta + sigma * zeta_k
  vector[K] alpha_k = X * beta + sigma * zeta_k;

  // Cell-level log-odds: alpha_jk = alpha_k + delta_v + omega * z_n
  vector[N_active] alpha_jk;
  for (n in 1:N_active)
    alpha_jk[n] = alpha_k[active_k[n]] + delta[v_n[n]] + omega * z_n[n];

  // Booth-level Teal share: weighted mixture over active SA1s
  vector[J] theta_j = rep_vector(0.0, J);
  for (n in 1:N_active)
    theta_j[active_j[n]] += w_jk[n] * inv_logit(alpha_jk[n]);
}

model {

  // Priors
  beta        ~ normal(0, sigma_beta);
  sigma       ~ normal(0, sigma_sigma);
  omega       ~ normal(0, sigma_omega);
  delta_free  ~ normal(0, sigma_delta);
  zeta_k      ~ std_normal();
  z_n         ~ std_normal();

  // Binomial likelihood on observed Teal counts
  y_teal ~ binomial(n_j, theta_j);
}

generated quantities {

  // SA1-level Teal share (probability scale)
  vector[K] theta_k = inv_logit(alpha_k);

  // Cell-level Teal share
  vector[N_active] theta_jk = inv_logit(alpha_jk);

  // Division-wide Teal share (vote-weighted)
  real theta_division;
  {
    real num = 0.0;
    real den = 0.0;
    for (k in 1:K) {
      num += n_k[k] * theta_k[k];
      den += n_k[k];
    }
    theta_division = num / den;
  }

  // Posterior predictive Teal counts at each booth
  array[J] int y_rep;
  for (j in 1:J)
    y_rep[j] = binomial_rng(n_j[j], theta_j[j]);
}
