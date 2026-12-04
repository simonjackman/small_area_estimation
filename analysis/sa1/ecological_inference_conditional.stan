// ecological_inference_conditional.stan
//
// Conditional Stan model for ecological inference.
// Takes exact integer allocations C[k,t,p] as data and samples
// the continuous parameters `Theta` and `delta`.

data {
  int<lower=1> K;
  int<lower=1> P;
  int<lower=1> T;

  array[K, T, P] int<lower=0> C;         // counts allocated to (k,t,p)

  vector<lower=0>[P] alpha;       // Dirichlet prior for Theta[k]
  real<lower=0> sigma_delta;      // prior sd for delta (for p=2..P)
}

transformed data {
  array[K, T] int<lower=0> n_kt;
  for (k in 1:K)
    for (t in 1:T) {
      n_kt[k, t] = 0;
      for (p in 1:P)
        n_kt[k, t] += C[k, t, p];
    }
}

parameters {
  array[K] simplex[P] Theta;            // per-SA1 vote shares (simplex over P)

  // delta[t,1] is fixed to 0 for identifiability; delta_raw holds p=2..P
  matrix[T, P - 1] delta_raw;
}

transformed parameters {
  matrix[T, P] delta = rep_matrix(0.0, T, P);
  for (t in 1:T)
    for (p in 2:P)
      delta[t, p] = delta_raw[t, p - 1];

  matrix[K, P] log_Theta;
  for (k in 1:K)
    for (p in 1:P)
      log_Theta[k, p] = log(Theta[k][p]);
}

model {
  // Priors
  for (k in 1:K)
    Theta[k] ~ dirichlet(alpha);

  to_vector(delta_raw) ~ normal(0, sigma_delta);

  // Multinomial likelihood for each (k,t) cell
  for (k in 1:K)
    for (t in 1:T) {
      if (n_kt[k, t] > 0) {
        vector[P] probs = softmax(to_vector(log_Theta[k]) + to_vector(delta[t]));
        target += multinomial_lpmf(C[k, t] | probs);
      }
    }
}

generated quantities {
  array[K, T, P] int C_rep;
  for (k in 1:K)
    for (t in 1:T) {
      vector[P] probs = softmax(to_vector(log_Theta[k]) + to_vector(delta[t]));
      if (n_kt[k, t] > 0) {
        array[P] int draw;
        draw = multinomial_rng(probs, n_kt[k, t]);
        for (p in 1:P) C_rep[k, t, p] = draw[p];
      } else {
        for (p in 1:P) C_rep[k, t, p] = 0;
      }
    }
}
