// ecological_inference.stan
//
// Ecological inference model for SA1 vote shares with polling place
// type intercept shifts.
//
// Model:
//   theta_tilde[j,k,p]  = softmax(log(Theta[k]) + delta[type[j]])
//   pi[j,p]             = sum_k w[j,k] * theta_tilde[j,k,p]
//   V[j,]               ~ Multinomial(n_j[j], pi[j,])
//   Theta[k,]           ~ Dirichlet(alpha)
//   delta[t,2:P]        ~ Normal(0, sigma_delta)   delta[t,1] = 0
//
// Polling place types:
//   1 = Ordinary  (baseline, delta fixed at 0)
//   2 = PPVC
//   3 = Postal
//   4 = Absent
//
// The softmax shift means voters from SA1 k at a PPVC/Postal/Absent
// polling place have systematically different vote shares from ordinary
// voters from the same SA1.  The forward equation holds in expectation
// for each type separately.

// ecological_inference_optimized.stan
data {
  int<lower=1> J;
  int<lower=1> K;
  int<lower=1> P;
  int<lower=1> N_nz;
  int<lower=1> T;

  array[N_nz] int<lower=1,upper=J> row_A;
  array[N_nz] int<lower=1,upper=K> col_A;
  vector<lower=0>[N_nz]            val_A;

  array[J] int<lower=1,upper=T>    pp_type;
  array[J] int<lower=0>            n_j;
  array[J, P] int<lower=0>         V;

  vector<lower=0>[P] alpha;
  real<lower=0>      sigma_delta;
}

transformed data {
  vector[N_nz] w;
  for (n in 1:N_nz)
    w[n] = val_A[n] / n_j[row_A[n]];
}

parameters {
  array[K] simplex[P] Theta;          // clearer shape: Theta[k] is simplex over P

  matrix[T-1, P-1] delta_raw;
}

transformed parameters {
  matrix[T, P] delta = rep_matrix(0.0, T, P);
  for (t in 2:T)
    for (p in 2:P)
      delta[t, p] = delta_raw[t-1, p-1];

  // log-Theta per SA1 (as vector) for stable softmax inputs
  matrix[K, P] log_Theta;
  for (k in 1:K)
    for (p in 1:P)
      log_Theta[k, p] = log(Theta[k][p]);

  // Precompute theta_tilde for every (k, t)
  array[K, T] vector[P] theta_tilde;
  for (k in 1:K)
    for (t in 1:T) {    
      vector[P] log_theta = to_vector(log_Theta[k]) + to_vector(delta[t]);
      theta_tilde[k, t] = softmax(log_theta);
    }

  // Build pi by accumulating weighted theta_tilde; no per-row renormalisation needed
  matrix[J, P] pi_raw = rep_matrix(0.0, J, P);
  for (n in 1:N_nz) {
    int j = row_A[n];
    int k = col_A[n];
    int t = pp_type[j];
    pi_raw[j] += w[n] * theta_tilde[k, t]'; // add row-vector contribution
  }
  matrix[J, P] pi = pi_raw; // each row should already sum to 1 if A rows sum to n_j
}

model {
  for (k in 1:K)
    Theta[k] ~ dirichlet(alpha);

  to_vector(delta_raw) ~ normal(0, sigma_delta);

  for (j in 1:J)
    V[j] ~ multinomial(to_vector(pi[j]));
}

generated quantities {
  vector[J] log_lik;
  array[J, P] int V_rep;

  for (j in 1:J) {
    log_lik[j] = multinomial_lpmf(V[j] | to_vector(pi[j]));
    V_rep[j]   = multinomial_rng(to_vector(pi[j]), n_j[j]);
  }
}