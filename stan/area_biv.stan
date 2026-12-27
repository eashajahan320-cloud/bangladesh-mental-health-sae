// M3 (mode 3): bivariate Fay-Herriot, correlated iid area effects (Bayesian analogue of Benavent & Morales 2016)
// M4 (mode 4): area-level shared component model (Knorr-Held & Best 2001) with BYM2 shared component
// both with variance smoothing; sampling correlation of the two direct estimators fixed at rs
functions {
#include functions.stan
}
data {
  int<lower=1> N; int<lower=0> K; matrix[N, K] X;
  array[N] vector[2] phat; matrix[N, 2] vhat; array[N, 2] int<lower=0, upper=1> has_v; vector[N] dfree; vector[N] n;
  real<lower=-1, upper=1> rs; int<lower=3, upper=4> mode;
  int<lower=0> N_edges; array[N_edges] int node1; array[N_edges] int node2;
  real<lower=0> scale; vector[N - 1] gam; real lam_phi; real lam_sigma;
  array[N] int<lower=0, upper=1> in_fit;
}
parameters {
  vector[2] alpha; matrix[K, 2] b;
  vector<lower=0>[2] sig; cholesky_factor_corr[2] Lc; matrix[N, 2] zz;   // specific (mode 4) or correlated iid (mode 3)
  real<lower=0> sig_s; real<lower=0, upper=1> rho; vector[N] zs; vector[N] us; real logdelta;  // shared (mode 4)
  vector[2] g0; vector[2] g1; vector[2] g2; vector<lower=0>[2] tau; matrix[N, 2] eps_v;
}
transformed parameters {
  matrix[N, 2] eta; matrix[N, 2] p; matrix[N, 2] logV; vector[N] shared = rep_vector(0, N);
  if (mode == 3) {
    matrix[N, 2] re = zz * diag_pre_multiply(sig, Lc)';
    for (k in 1:2) eta[, k] = alpha[k] + X * b[, k] + re[, k];
  } else {
    shared = sig_s * (sqrt(1 - rho) * zs + sqrt(rho / scale) * us);
    eta[, 1] = alpha[1] + X * b[, 1] + exp(logdelta) * shared + sig[1] * zz[, 1];
    eta[, 2] = alpha[2] + X * b[, 2] + exp(-logdelta) * shared + sig[2] * zz[, 2];
  }
  p = inv_logit(eta);
  for (k in 1:2) logV[, k] = g0[k] + g1[k] * log(p[, k] .* (1 - p[, k])) + g2[k] * log(n) + tau[k] * eps_v[, k];
}
model {
  alpha ~ normal(0, 5); to_vector(b) ~ normal(0, 1); sig ~ exponential(lam_sigma); Lc ~ lkj_corr_cholesky(2);
  to_vector(zz) ~ normal(0, 1);
  if (mode == 4) { sig_s ~ exponential(lam_sigma); rho ~ pc_bym2_phi(gam, lam_phi); us ~ icar(N, node1, node2); }
  else { sig_s ~ exponential(lam_sigma); rho ~ beta(1, 1); us ~ normal(0, 1); }
  zs ~ normal(0, 1); logdelta ~ normal(0, 0.5);
  g0 ~ normal(0, 5); g1 ~ normal(1, 1); g2 ~ normal(-1, 1); tau ~ normal(0, 1); to_vector(eps_v) ~ normal(0, 1);
  for (i in 1:N) if (in_fit[i]) {
    vector[2] s = sqrt(exp(logV[i]'));
    matrix[2, 2] S = [[square(s[1]), rs * s[1] * s[2]], [rs * s[1] * s[2], square(s[2])]];
    phat[i] ~ multi_normal(p[i]', S);
    for (k in 1:2) if (has_v[i, k]) target += chi_square_lpdf(dfree[i] * vhat[i, k] / exp(logV[i, k]) | dfree[i]) + log(dfree[i]) - logV[i, k];
  }
}
generated quantities {
  vector[N] log_lik; real cor_re = multiply_lower_tri_self_transpose(Lc)[1, 2];
  for (i in 1:N) {
    vector[2] s = sqrt(exp(logV[i]'));
    matrix[2, 2] S = [[square(s[1]), rs * s[1] * s[2]], [rs * s[1] * s[2], square(s[2])]];
    log_lik[i] = multi_normal_lpdf(phat[i] | p[i]', S);
  }
}
