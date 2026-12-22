data {
  int<lower=1> N;
  int<lower=1> K;
  int<lower=1> J;
  int<lower=1> L;
  int<lower=1, upper=3> family;
  int<lower=0, upper=1> ar;
  int<lower=2> C;
  matrix[N, K] X;
  matrix[N, L] Z;
  array[N] int<lower=1, upper=J> id;
  array[N] int<lower=0> prev;
  array[N] int<lower=1> gap;
  vector[N] y;
  array[N] int<lower=0> successes;
  array[N] int<lower=0> trials;
  array[N] int<lower=1, upper=C> category;
  vector[K] beta_mean;
  vector<lower=0>[K] beta_sd;
  vector<lower=0>[L] tau_sd;
  real<lower=0> sigma_sd;
}
parameters {
  vector[K] beta;
  vector<lower=0>[L] tau;
  vector[J] b0;
  matrix[J, L - 1] z_slope;
  vector<lower=0>[family == 1] sigma;
  ordered[family == 3 ? C - 1 : 0] cutpoints;
  vector<lower=-0.98, upper=0.98>[ar] rho;
}
transformed parameters {
  vector[N] eta = X * beta;
  for (n in 1:N) {
    eta[n] += b0[id[n]];
    for (l in 2:L) eta[n] += Z[n, l] * tau[l] * z_slope[id[n], l - 1];
  }
}
model {
  beta ~ normal(beta_mean, beta_sd);
  tau ~ normal(0, tau_sd);
  b0 ~ normal(0, tau[1]);
  to_vector(z_slope) ~ std_normal();
  if (family == 1) {
    sigma ~ normal(0, sigma_sd);
    if (ar) {
      rho ~ normal(0, 0.5);
      for (n in 1:N) {
        real location = eta[n];
        real scale = sigma[1];
        if (prev[n] > 0) {
          real r = pow(rho[1], gap[n]);
          location += r * (y[prev[n]] - eta[prev[n]]);
          scale *= sqrt(1 - square(r));
        }
        y[n] ~ normal(location, scale);
      }
    } else y ~ normal(eta, sigma[1]);
  } else if (family == 2) {
    successes ~ binomial_logit(trials, eta);
  } else {
    cutpoints ~ normal(0, 2.5);
    category ~ ordered_logistic(eta, cutpoints);
  }
}
