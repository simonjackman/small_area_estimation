// mv_model_fe.stan
//
// Multivariate hierarchical model for all-party SA1 vote shares,
// with η_k treated as fixed effects (no cross-SA1 shrinkage).
//
// Level 1: Eta_k[k] are free parameters — each SA1 gets its own
//          log-odds vector, identified purely by the booth data flowing
//          through the allocation matrix.  An independent weakly-
//          informative prior N(0, sigma_eta) regularises each element
//          but imposes no shrinkage across SA1s.
//
// Level 2 (cell, polling place × SA1):
//   Eta_jk[n] ~ multi_normal(Eta_k[k] + delta_v, Omega)
//
// Level 3 (observed booth counts):
//   pi_j       = sum_{active k} w_{jk} * softmax([Eta_jk[n], 0])
//   V[j]      ~ multinomial(pi_j)
//
// Compare to mv_model_nocov.stan: the entire Level 1 random-effects
// structure (mu, z_k, L_Sigma, sigma_tau) is removed.  Eta_k has no
// pooling across SA1s; the posterior width for each SA1 reflects the
// true identifiability from the booth-allocation geometry.
//
// Note: SA1s covered only by postal / absent booths (which spread weight
// across 420+ SA1s) will have wide marginal posteriors — this is correct,
// not a model failure.
//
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

  // SA1 totals
  array[K] int<lower=0> n_k;

  // Prior scales
  real<lower=0> sigma_eta;     // independent prior on each Eta_k element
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

  // Level 1: fixed effects — one log-odds vector per SA1, no pooling
  matrix[K, P-1] Eta_k;

  // Level 2
  matrix[N_active, P-1]     z_n;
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

  // Independent weakly-informative prior on SA1 log-odds (no cross-SA1 shrinkage)
  to_vector(Eta_k) ~ normal(0, sigma_eta);

  // Level 2
  to_vector(z_n)        ~ std_normal();
  L_Omega               ~ lkj_corr_cholesky(2.0);
  omega_tau             ~ normal(0, sigma_Omega);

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
