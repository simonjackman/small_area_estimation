// sa1_model_mrf.stan
//
// SA1-level vote share model with MRF empirical Bayes prior.
//
// The MRF fitted surface from MCEM (Eta_prior) is passed as fixed data
// and used as the prior mean for each SA1's log-odds.  Stan estimates the
// SA1-level residual covariance Sigma and venue offsets Delta, and produces
// a proper posterior over Theta_k.
//
// Model:
//   Level 1 (SA1):
//     Eta_k[k] ~ multi_normal(Eta_prior[k], Sigma)
//     Theta_k  = softmax([Eta_k[k], 0])
//
//   Level 2 (booth aggregation, no latent theta_{jk}):
//     pi_j[p]  = sum_k (A_{jk} / n_j) * softmax(Eta_k[k] + delta_{v(j)})
//
//   Level 3 (observed counts):
//     V[j]     ~ multinomial(pi_j)
//
// Parameterisation:
//   - Non-centred for Eta_k: z_k ~ N(0,I), Eta_k = Eta_prior + L_full * z_k
//     (avoids funnel geometry; trivial std_normal prior on z_k)
//   - Cholesky factored Sigma = diag(sigma_tau) * L_Sigma * L_Sigma' * diag(sigma_tau)
//   - Sparse A_raw: only N_active (j,k) pairs with A_{jk} > 0 are passed
//   - Venue effects: ordinary = reference (Delta[:,1] = 0); Delta_free for others
//
// Note: Level 2 within-booth heterogeneity (Omega) is not modelled here.
// The credible intervals on Theta_k reflect SA1-level posterior uncertainty
// given Sigma and the observed booth vote counts.

data {

  int<lower=1> J;              // polling places
  int<lower=1> K;              // SA1s
  int<lower=1> P;              // parties (including informal reference)
  int<lower=1> N_active;       // number of active (j,k) pairs in A_raw
  int<lower=1> n_venue_types;  // number of venue types (ordinary = type 1)

  // Sparse allocation matrix: active (j,k) pairs only
  array[N_active] int<lower=1,upper=J> active_j;
  array[N_active] int<lower=1,upper=K> active_k;
  vector<lower=0>[N_active] A_jk;          // raw vote allocation weight

  // Observed counts and booth totals
  array[J] int<lower=1>    n_j;            // booth total votes
  array[J, P] int<lower=0> V;             // observed booth x party counts
  array[J] int<lower=1,upper=4> venue_type;

  // SA1 totals (for division-wide share in generated quantities)
  array[K] int<lower=0> n_k;

  // MRF prior mean: Eta_k_hat from MCEM (K x P-1)
  matrix[K, P-1] Eta_prior;

  // Prior scales
  real<lower=0> sigma_Sigma;   // half-normal scale for sigma_tau (SA1 residual SD)
  real<lower=0> sigma_delta;   // normal scale for venue offsets
}

transformed data {

  // Precompute normalised allocation weights and venue type per active pair
  vector<lower=0>[N_active] w_jk;   // A_jk[n] / n_j[active_j[n]]
  array[N_active] int<lower=1> v_n; // venue_type[active_j[n]]

  for (n in 1:N_active) {
    w_jk[n] = A_jk[n] / n_j[active_j[n]];
    v_n[n]  = venue_type[active_j[n]];
  }
}

parameters {

  // Non-centred SA1 residuals: Eta_k = Eta_prior + L_full * z_k
  matrix[K, P-1] z_k;

  // SA1 residual covariance: Sigma = diag(sigma_tau) * R * diag(sigma_tau)
  cholesky_factor_corr[P-1] L_Sigma;       // Cholesky of correlation R
  vector<lower=0>[P-1]      sigma_tau;     // per-party residual SD

  // Venue offsets — ordinary (type 1) is the reference, fixed to zero
  matrix[P-1, n_venue_types - 1] Delta_free;
}

transformed parameters {

  // Full venue offset matrix (P-1) x n_venue_types; column 1 = 0
  matrix[P-1, n_venue_types] Delta;

  // SA1-level log-odds
  matrix[K, P-1] Eta_k;

  // ---- Delta --------------------------------------------------
  for (p in 1:(P-1)) Delta[p, 1] = 0.0;
  if (n_venue_types > 1)
    Delta[, 2:n_venue_types] = Delta_free;

  // ---- Eta_k (non-centred) ------------------------------------
  {
    matrix[P-1, P-1] L_full = diag_pre_multiply(sigma_tau, L_Sigma);
    for (k in 1:K)
      Eta_k[k] = Eta_prior[k] + (L_full * to_vector(z_k[k]))';
  }
}

model {

  // ---- Priors -------------------------------------------------
  to_vector(z_k) ~ std_normal();
  L_Sigma        ~ lkj_corr_cholesky(2.0);
  sigma_tau      ~ normal(0, sigma_Sigma);
  to_vector(Delta_free) ~ normal(0, sigma_delta);

  // ---- Multinomial likelihood ---------------------------------
  // Build booth-level mixing proportions from sparse active pairs,
  // then evaluate multinomial log-prob for observed vote counts.
  {
    array[J] vector[P] pi_j;
    for (j in 1:J) pi_j[j] = rep_vector(0.0, P);

    for (n in 1:N_active) {
      int j = active_j[n];
      int k = active_k[n];

      vector[P] eta;
      eta[1:(P-1)] = Eta_k[k]' + Delta[, v_n[n]];
      eta[P]       = 0.0;

      pi_j[j] += w_jk[n] * softmax(eta);
    }

    for (j in 1:J)
      V[j] ~ multinomial(pi_j[j] / sum(pi_j[j]));
  }
}

generated quantities {

  // ---- SA1-level vote share simplexes (K x P) -----------------
  matrix[K, P] Theta_k;
  for (k in 1:K) {
    vector[P] eta;
    eta[1:(P-1)] = Eta_k[k]';
    eta[P]       = 0.0;
    Theta_k[k]   = to_row_vector(softmax(eta));
  }

  // ---- Division-wide vote shares ------------------------------
  vector[P] theta_division = rep_vector(0.0, P);
  {
    int n_total = sum(n_k);
    for (k in 1:K)
      theta_division += n_k[k] * to_vector(Theta_k[k]);
    theta_division /= n_total;
  }

  // ---- Posterior predictive check -----------------------------
  array[J] array[P] int y_rep;
  {
    array[J] vector[P] pi_j;
    for (j in 1:J) pi_j[j] = rep_vector(0.0, P);

    for (n in 1:N_active) {
      int j = active_j[n];
      int k = active_k[n];

      vector[P] eta;
      eta[1:(P-1)] = Eta_k[k]' + Delta[, v_n[n]];
      eta[P]       = 0.0;

      pi_j[j] += w_jk[n] * softmax(eta);
    }

    for (j in 1:J)
      y_rep[j] = multinomial_rng(pi_j[j] / sum(pi_j[j]), n_j[j]);
  }
}
