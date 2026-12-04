// sa1_model.stan
//
// Bayesian model for SA1-level vote share estimation
// with SA1-level demographic covariates.
//
// Model:
//   y_{jk} ~ Multinomial(theta_k, n_{jk})       [cell-level, latent]
//   y_j     = sum_k y_{jk}                       [additivity, hard]
//   theta_k = softmax(alpha + Beta * z_k)        [multinomial logistic]
//
// The cell-level multinomial is marginalised analytically.
// The sum y_j = sum_k y_{jk} of independent multinomials is approximated
// by a multivariate normal (valid for moderate-to-large n_{jk}):
//
//   y_j | theta ~ MVN(mu_j, Sigma_j)
//
//   mu_j    = sum_k n_{jk} * theta_k
//   Sigma_j = sum_k n_{jk} * (diag(theta_k) - theta_k * theta_k')
//             + sigma_reg * I_P    [regularisation]
//
// This correctly captures:
//   - Within-SA1 multinomial sampling variance
//   - Between-SA1 heterogeneity in theta_k
//   - No assumption that the forward equation A*Theta = Y holds exactly:
//     theta_{jkp} varies around theta_{kp} via multinomial noise
//
// Venue effects delta_j (optional): systematic shifts at PPVCs,
// postal, pre-poll booths in log-odds space, sum-to-zero across parties.

data {

  int<lower=1> J;            // polling places
  int<lower=1> K;            // SA1s
  int<lower=1> P;            // parties
  int<lower=1> Q;            // SA1-level covariates

  // Allocation matrix (raw counts)
  array[J, K] int<lower=0> A_raw;

  // Observed vote counts at each polling place
  array[J, P] int<lower=0> V;

  // SA1-level covariates (K x Q, centred and scaled)
  matrix[K, Q] Z;

  // Venue type for each polling place
  array[J] int<lower=1> venue_type;
  int<lower=1> n_venue_types;

  // Prior scales
  real<lower=0> sigma_alpha;
  real<lower=0> sigma_beta;
  real<lower=0> sigma_delta;

  // Diagonal regularisation for Sigma_j (prevents near-singularity
  // at small polling places where few SA1s contribute)
  real<lower=0> sigma_reg;

  // Use venue effects?
  int<lower=0, upper=1> use_venue_effects;
}

transformed data {

  // Polling place turnout and row-normalised allocation
  array[J] int<lower=1> n_j;
  array[K] int<lower=0> n_k;

  for (j in 1:J) {
    int s = 0;
    for (k in 1:K) s += A_raw[j, k];
    n_j[j] = s;
  }
  for (k in 1:K) {
    int s = 0;
    for (j in 1:J) s += A_raw[j, k];
    n_k[k] = s;
  }
}

parameters {

  // Intercepts (P-1 free; party P is reference, fixed to 0)
  vector[P-1] alpha;

  // Covariate effects: (P-1) x Q
  matrix[P-1, Q] Beta;

  // Venue effects: (P-1) x n_venue_types
  matrix[P-1, n_venue_types] Delta_raw;
}

transformed parameters {

  // ---- SA1-level vote shares ----------------------------------
  // theta_k = softmax(alpha + Beta * z_k + venue_shift_k)
  // No venue effect at the SA1 level -- venue effects enter
  // through the polling place likelihood below if enabled.

  matrix[K, P] Theta_k;

  for (k in 1:K) {
    vector[P] eta;
    eta[1:(P-1)] = alpha + Beta * to_vector(Z[k]);
    eta[P]       = 0.0;
    Theta_k[k]   = to_row_vector(softmax(eta));
  }

  // ---- Polling-place predicted mean and covariance ------------
  //
  // mu_j[j]    = sum_k n_{jk} * theta_k    (P-vector)
  // Sigma_j[j] = sum_k n_{jk} * Sigma_k    (P x P)
  //
  // where Sigma_k = diag(theta_k) - theta_k * theta_k'
  // is the multinomial covariance of SA1 k.
  //
  // With venue effects, theta_k at polling place j is shifted:
  //   eta_{jk} = logit(theta_k) + delta_{venue_type[j]}
  //   theta_{jk} = softmax(eta_{jk})
  // and mu_j and Sigma_j use theta_{jk} rather than theta_k.

  array[J] vector[P]    mu_j;
  array[J] matrix[P, P] Sigma_j;

  for (j in 1:J) {

    mu_j[j]    = rep_vector(0.0, P);
    Sigma_j[j] = diag_matrix(rep_vector(sigma_reg, P));

    for (k in 1:K) {

      real n_jk = A_raw[j, k];
      if (n_jk == 0) continue;

      // SA1-level share, possibly shifted by venue effect
      vector[P] th_k;

      if (use_venue_effects) {
        int v = venue_type[j];
        vector[P] eta_k;
        // Log-odds of theta_k shifted by venue effect delta_v
        vector[P] log_th  = log(to_vector(Theta_k[k]));
        eta_k[1:(P-1)]    = log_th[1:(P-1)] - log_th[P]
                            + to_vector(Delta_raw[, v]);
        eta_k[P]          = 0.0;
        th_k              = softmax(eta_k);
      } else {
        th_k = to_vector(Theta_k[k]);
      }

      // Mean contribution: n_{jk} * theta_k
      mu_j[j] += n_jk * th_k;

      // Covariance contribution: n_{jk} * (diag(theta_k) - theta_k theta_k')
      Sigma_j[j] += n_jk * (diag_matrix(th_k) - th_k * th_k');
    }
  }
}

model {

  // ---- Priors -------------------------------------------------

  alpha              ~ normal(0, sigma_alpha);
  to_vector(Beta)    ~ normal(0, sigma_beta);

  if (use_venue_effects) {
    to_vector(Delta_raw) ~ normal(0, sigma_delta);
    // Soft sum-to-zero across parties for each venue type
    for (v in 1:n_venue_types) {
      sum(Delta_raw[, v]) ~ normal(0, 0.001);
    }
  }

  // ---- Likelihood ---------------------------------------------
  //
  // MVN approximation to sum of independent multinomials:
  //   y_j ~ MVN(mu_j, Sigma_j)
  //
  // The forward equation is NOT assumed to hold exactly.
  // Deviations of y_j from mu_j reflect:
  //   (a) within-SA1 multinomial sampling noise (captured in Sigma_j)
  //   (b) genuine within-SA1 heterogeneity across polling places
  //       (theta_{jkp} varying around theta_{kp})
  //
  // Working in vote count space so Sigma_j correctly scales with n_j.

  for (j in 1:J) {
    to_vector(V[j]) ~ multi_normal(mu_j[j], Sigma_j[j]);
  }
}

generated quantities {

  // ---- Posterior predictive check -----------------------------
  array[J] vector[P] y_rep;
  for (j in 1:J) {
    y_rep[j] = multi_normal_rng(mu_j[j], Sigma_j[j]);
  }

  // ---- Forward equation residuals (diagnostic) ----------------
  // How far are the predicted means from the observed shares?
  // Large residuals indicate model misfit or covariate inadequacy.
  matrix[J, P] fwd_resid;
  for (j in 1:J) {
    for (p in 1:P) {
      fwd_resid[j, p] = V[j, p] - mu_j[j][p];
    }
  }

  // ---- Division-wide vote shares ------------------------------
  vector[P] theta_division;
  {
    vector[P] total    = rep_vector(0.0, P);
    int       n_total  = 0;
    for (k in 1:K) {
      total   += n_k[k] * to_vector(Theta_k[k]);
      n_total += n_k[k];
    }
    theta_division = total / n_total;
  }
}
