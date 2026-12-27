# A07 - graph inputs for BYM2 in Stan: edges, Riebler scaling factor, PC-prior constants for the mixing parameter
source("A00_setup.R")
nb <- readRDS(file.path(CLN, "district_adjacency.rds")); N <- length(nb)
stopifnot(n.comp.nb(nb)$nc == 1)                       # connected graph (Bhola linked to nearest district)
W <- nb2mat(nb, style = "B", zero.policy = TRUE); W <- (W + t(W)) > 0
Q <- diag(rowSums(W)) - W * 1
e <- eigen(Q, symmetric = TRUE)
pos <- e$values > 1e-8; stopifnot(sum(!pos) == 1)
Qginv <- e$vectors[, pos] %*% diag(1 / e$values[pos]) %*% t(e$vectors[, pos])
scale <- exp(mean(log(diag(Qginv))))                   # geometric mean of marginal variances (Riebler et al. 2016)
gam <- (1 / e$values[pos]) / scale                     # eigenvalues of the scaled generalised inverse (N-1 non-null)
kld <- function(phi) 0.5 * sum(phi * (gam - 1) - log1p(phi * (gam - 1)))
dfun <- function(phi) sqrt(2 * kld(phi))
# PC prior: P(phi < 0.5) = 2/3 (Riebler et al. 2016 default), exponential on d truncated to [0, d(1)]
d1 <- dfun(1 - 1e-9); dU <- dfun(0.5)
lam_phi <- uniroot(function(l) (1 - exp(-l * dU)) / (1 - exp(-l * d1)) - 2/3, c(1e-6, 100))$root
lam_sigma <- -log(0.01) / 1                            # PC prior: P(sigma > 1) = 0.01
ed <- which(upper.tri(W) & W, arr.ind = TRUE)
G <- list(N = N, N_edges = nrow(ed), node1 = ed[, 1], node2 = ed[, 2], scale = scale,
          gam = gam, lam_phi = lam_phi, lam_sigma = lam_sigma)
saveRDS(G, file.path(MOD, "graph_stan.rds"))
cat("N =", N, " edges =", G$N_edges, " scaling factor =", round(scale, 4), " lambda_phi =", round(lam_phi, 4), "\n")
