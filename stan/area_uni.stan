// M1 / M2: univariate area-level model with spatial variance smoothing (Gao & Wakefield 2023)
// sampling: phat ~ N(p, V); V-hat ~ scaled chi-square(d); log V ~ N(GVF(p, n), tau); logit p = a + Xb + u
functions {
#include functions.stan
}
data {
  int<lower=1> N; int<lower=0> K; matrix[N, K] X;
  vector[N] phat; vector[N] vhat; array[N] int<lower=0, upper=1> has_v; vector[N] dfree; vector[N] n;
  int<lower=0, upper=1> spatial;
  int<lower=0> N_edges; array[N_edges] int node1; array[N_edges] int node2;
  real<lower=0> scale; vector[N - 1] gam; real lam_phi; real lam_sigma;
  array[N] int<lower=0, upper=1> in_fit;         // 0 = held out (cross-validation)
}
parameters {
  real alpha; vector[K] b; real<lower=0> sigma; real<lower=0, upper=1> rho;
  vector[N] z; vector[N] u;
  real g0; real g1; real g2; real<lower=0> tau; vector[N] eps_v;
}
transformed parameters {
  vector[N] re = spatial ? sigma * (sqrt(1 - rho) * z + sqrt(rho / scale) * u) : sigma * z;
  vector[N] p = inv_logit(alpha + X * b + re);
  vector[N] logV = g0 + g1 * log(p .* (1 - p)) + g2 * log(n) + tau * eps_v;
}
model {
  alpha ~ normal(0, 5); b ~ normal(0, 1);
  sigma ~ exponential(lam_sigma);
  if (spatial) { rho ~ pc_bym2_phi(gam, lam_phi); u ~ icar(N, node1, node2); } else { rho ~ beta(1, 1); u ~ normal(0, 1); }
  z ~ normal(0, 1);
  g0 ~ normal(0, 5); g1 ~ normal(1, 1); g2 ~ normal(-1, 1); tau ~ normal(0, 1); eps_v ~ normal(0, 1);
  for (i in 1:N) if (in_fit[i]) {
    phat[i] ~ normal(p[i], sqrt(exp(logV[i])));
    if (has_v[i]) target += chi_square_lpdf(dfree[i] * vhat[i] / exp(logV[i]) | dfree[i]) + log(dfree[i]) - logV[i];
  }
}
generated quantities {
  vector[N] log_lik;
  for (i in 1:N) log_lik[i] = normal_lpdf(phat[i] | p[i], sqrt(exp(logV[i])));
}
