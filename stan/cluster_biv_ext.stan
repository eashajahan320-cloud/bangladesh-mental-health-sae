// Extended M5 for review checks: optional cluster weights (pseudo-likelihood), optional BYM2 outcome-specific
// components under the shared model, and posterior predictive replicates of the four cells.
// M5: cluster-level bivariate binary shared component model (vectorised).
// For cluster c in district i: counts of (dep, anx) = (1,1), (1,0), (0,1), (0,0) ~ multinomial with cell
// probabilities from marginal logits eta1, eta2 and a global depression-anxiety log odds ratio (Plackett/Dale).
// eta_k = a_k + bu_k * urban + X_i b_k + [shared: delta^{+/-1} phi_i + psi_ki] or [separate: BYM2_k] + e_kc
// e_c ~ bivariate normal (cluster overdispersion). District prevalence integrates e_c (Gauss-Hermite) and
// averages urban/rural strata with census weights.
functions {
#include functions.stan
  vector p11_vec(vector p1, vector p2, real lor) {
    real psi = exp(lor);
    vector[num_elements(p1)] a = 1 + (p1 + p2) * (psi - 1);
    return (a - sqrt(square(a) - 4 * psi * (psi - 1) * (p1 .* p2))) / (2 * (psi - 1));
  }
}
data {
  int<lower=1> C; int<lower=1> N; int<lower=0> K; matrix[N, K] X;
  array[C] int<lower=1, upper=N> area; vector[C] urban; array[C, 4] int<lower=0> y;   // y: 11, 10, 01, 00
  int<lower=0, upper=1> shared_model;                // 1 = shared component (M5), 0 = separate BYM2 (M5-sep)
  int<lower=0> N_edges; array[N_edges] int node1; array[N_edges] int node2;
  real<lower=0> scale; vector[N - 1] gam; real lam_phi; real lam_sigma;
  vector<lower=0, upper=1>[N] qurb; int<lower=1> NG; vector[NG] gh_x; vector[NG] gh_w;
  array[C] int<lower=0, upper=1> in_fit;
  vector<lower=0>[C] wt; int<lower=0, upper=1> spec_spatial;
}
transformed data {
  int S = shared_model; int NS = shared_model ? N : 0; int SP = (1 - S) + S * spec_spatial; int NP = SP ? N : 0;
  vector[C] y11 = to_vector(y[, 1]); vector[C] y10 = to_vector(y[, 2]);
  vector[C] y01 = to_vector(y[, 3]); vector[C] y00 = to_vector(y[, 4]);
  vector[C] w = to_vector(in_fit) .* wt;
  array[C] int ntot;
  vector[C] lmc;                                     // log multinomial coefficients (for log_lik only)
  for (c in 1:C) lmc[c] = lgamma(sum(y[c]) + 1) - lgamma(y[c, 1] + 1) - lgamma(y[c, 2] + 1) - lgamma(y[c, 3] + 1) - lgamma(y[c, 4] + 1);
  for (c in 1:C) ntot[c] = sum(y[c]);
}
parameters {
  vector[2] a; vector[2] bu; matrix[K, 2] b; real lor;
  array[S] real<lower=0> sig_s; array[S] real<lower=0, upper=1> rho_s; vector[NS] zs; vector[NS] us; array[S] real logdelta;
  vector<lower=0>[2] sig_k; array[SP] vector<lower=0, upper=1>[2] rho_k; matrix[N, 2] zk; matrix[NP, 2] uk;
  vector<lower=0>[2] tau_c; cholesky_factor_corr[2] Lcl; matrix[C, 2] zc;
}
transformed parameters {
  matrix[N, 2] area_eff; vector[N] phi = rep_vector(0, N);
  if (S) {
    phi = sig_s[1] * (sqrt(1 - rho_s[1]) * zs + sqrt(rho_s[1] / scale) * us);
    if (spec_spatial) {
      for (k in 1:2) area_eff[, k] = sig_k[k] * (sqrt(1 - rho_k[1][k]) * zk[, k] + sqrt(rho_k[1][k] / scale) * uk[, k]);
      area_eff[, 1] += exp(logdelta[1]) * phi; area_eff[, 2] += exp(-logdelta[1]) * phi;
    } else {
      area_eff[, 1] = exp(logdelta[1]) * phi + sig_k[1] * zk[, 1];
      area_eff[, 2] = exp(-logdelta[1]) * phi + sig_k[2] * zk[, 2];
    }
  } else {
    for (k in 1:2) area_eff[, k] = sig_k[k] * (sqrt(1 - rho_k[1][k]) * zk[, k] + sqrt(rho_k[1][k] / scale) * uk[, k]);
  }
}
model {
  matrix[C, 2] ec = zc * diag_pre_multiply(tau_c, Lcl)';
  matrix[N, 2] lin = X * b + area_eff;
  vector[C] p1 = inv_logit(a[1] + bu[1] * urban + lin[area, 1] + ec[, 1]);
  vector[C] p2 = inv_logit(a[2] + bu[2] * urban + lin[area, 2] + ec[, 2]);
  vector[C] q11 = p11_vec(p1, p2, lor);
  a ~ normal(0, 5); bu ~ normal(0, 1); to_vector(b) ~ normal(0, 1); lor ~ normal(0, 3);
  sig_k ~ exponential(lam_sigma); to_vector(zk) ~ normal(0, 1);
  tau_c ~ normal(0, 1); Lcl ~ lkj_corr_cholesky(2); to_vector(zc) ~ normal(0, 1);
  if (S) {
    sig_s[1] ~ exponential(lam_sigma); zs ~ normal(0, 1); logdelta[1] ~ normal(0, 0.5);
    rho_s[1] ~ pc_bym2_phi(gam, lam_phi); us ~ icar(N, node1, node2);
  }
  if (SP) {
    for (k in 1:2) { rho_k[1][k] ~ pc_bym2_phi(gam, lam_phi); uk[, k] ~ icar(N, node1, node2); }
  }
  target += dot_product(w, y11 .* log(q11 + 1e-12) + y10 .* log(p1 - q11 + 1e-12)
                           + y01 .* log(p2 - q11 + 1e-12) + y00 .* log1m(p1 + p2 - q11 - 1e-12));
}
generated quantities {
  array[4] int yrep_tot = {0, 0, 0, 0};
  array[N, 4] int yrep_dist;
  matrix[N, 3] prev;                 // columns: depression, anxiety, CAD (district, census-weighted urban/rural)
  vector[C] log_lik;
  real cor_cluster = multiply_lower_tri_self_transpose(Lcl)[1, 2];
  real delta = S ? exp(logdelta[1]) : 1;
  {
    matrix[2, 2] L = diag_pre_multiply(tau_c, Lcl);
    matrix[C, 2] ec = zc * L';
    matrix[N, 2] lin = X * b + area_eff;
    vector[C] p1 = inv_logit(a[1] + bu[1] * urban + lin[area, 1] + ec[, 1]);
    vector[C] p2 = inv_logit(a[2] + bu[2] * urban + lin[area, 2] + ec[, 2]);
    vector[C] q11 = p11_vec(p1, p2, lor);
    log_lik = lmc + y11 .* log(q11 + 1e-12) + y10 .* log(p1 - q11 + 1e-12) + y01 .* log(p2 - q11 + 1e-12)
              + y00 .* log1m(p1 + p2 - q11 - 1e-12);
    for (i in 1:N) for (j in 1:4) yrep_dist[i, j] = 0;
    for (c in 1:C) {
      vector[4] pr = [fmax(q11[c], 1e-12), fmax(p1[c] - q11[c], 1e-12), fmax(p2[c] - q11[c], 1e-12), fmax(1 - p1[c] - p2[c] + q11[c], 1e-12)]';
      array[4] int yr = multinomial_rng(pr / sum(pr), ntot[c]);
      for (j in 1:4) { yrep_tot[j] += yr[j]; yrep_dist[area[c], j] += yr[j]; }
    }
    for (i in 1:N) {
      vector[3] s = rep_vector(0, 3);
      for (u in 0:1) {
        vector[3] m = rep_vector(0, 3);
        real wu = u == 1 ? qurb[i] : 1 - qurb[i];
        for (g in 1:NG) for (h in 1:NG) {
          vector[2] e = L * [gh_x[g], gh_x[h]]';
          real r1 = inv_logit(a[1] + bu[1] * u + lin[i, 1] + e[1]);
          real r2 = inv_logit(a[2] + bu[2] * u + lin[i, 2] + e[2]);
          m += gh_w[g] * gh_w[h] * [r1, r2, p11_plackett(r1, r2, lor)]';
        }
        s += wu * m;
      }
      prev[i] = s';
    }
  }
}
