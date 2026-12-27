  // PC prior for the BYM2 mixing parameter (Riebler et al. 2016); gam = non-null eigenvalues
  // of the scaled generalised inverse of the ICAR precision; exponential on d(phi) = sqrt(2 KLD)
  real pc_bym2_phi_lpdf(real phi, vector gam, real lam) {
    vector[num_elements(gam)] g1 = gam - 1;
    real kld = 0.5 * sum(phi * g1 - log1p(phi * g1));
    real dk  = 0.5 * sum(g1 .* (1 - inv(1 + phi * g1)));
    real d   = sqrt(2 * fmax(kld, 1e-14));
    return log(lam) - lam * d + log(fabs(dk) + 1e-14) - log(d);
  }
  real icar_lpdf(vector u, int N, array[] int n1, array[] int n2) {
    return -0.5 * dot_self(u[n1] - u[n2]) + normal_lpdf(sum(u) | 0, 0.001 * N);
  }
  // Plackett (Dale) joint probability P(Y1 = 1, Y2 = 1) from marginals and odds ratio exp(lor)
  real p11_plackett(real p1, real p2, real lor) {
    real psi = exp(lor);
    if (fabs(psi - 1) < 1e-8) return p1 * p2;
    real a = 1 + (p1 + p2) * (psi - 1);
    return (a - sqrt(square(a) - 4 * psi * (psi - 1) * p1 * p2)) / (2 * (psi - 1));
  }
