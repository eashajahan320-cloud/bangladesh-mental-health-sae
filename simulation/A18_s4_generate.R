# A18_s4_generate.R - data generation for scenario S4 ("area-level truth"), sourced by A18_simulation.R, A18c and A18d.
# Added after review, to test whether the simulation favours cluster-level models. Here the data follow the
# structure that the AREA-LEVEL models assume:
#  (i)  true district prevalences come from the area-level shared component model M4 fitted to the real data
#       (posterior medians): eta_ik = alpha_k + x_i'b_k + delta^(+/-1) phi_i + sig_k z_ik, phi_i ~ BYM2(sig_s, rho);
#  (ii) women within a district are exchangeable: no cluster effects and no urban-rural difference, so the
#       district prevalence is the only structure and the cluster-level model's cluster effects are superfluous;
#  (iii) depression and anxiety are linked within women by the Plackett odds ratio of M5 (as in S1-S3).
# Truth: the district prevalences themselves; CAD from the Plackett formula.
f4 <- readRDS(file.path(MOD, "fit_M4_main.rds")); med4 <- function(v) median(f4$draws[[v]])
XA <- SD$area$biv$X; KA <- ncol(XA)
al <- c(med4("alpha[1]"), med4("alpha[2]"))
B4 <- if (KA > 0) sapply(1:2, function(k) sapply(1:KA, function(j) med4(sprintf("b[%d,%d]", j, k)))) else matrix(0, 0, 2)
Q <- matrix(0, N, N); Q[cbind(G$node1, G$node2)] <- -1; Q[cbind(G$node2, G$node1)] <- -1; diag(Q) <- -rowSums(Q)
eQ <- eigen(Q, symmetric = TRUE); keep <- eQ$values > 1e-8
ricar <- function() as.vector(eQ$vectors[, keep] %*% (rnorm(sum(keep)) / sqrt(eQ$values[keep])))
bym2 <- function(s, rho) s * (sqrt(1 - rho) * rnorm(N) + sqrt(rho / G$scale) * ricar())
phi <- bym2(med4("sig_s"), med4("rho")); dl <- exp(med4("logdelta"))
AE <- cbind(dl * phi + med4("sig[1]") * rnorm(N), phi / dl + med4("sig[2]") * rnorm(N))
P4 <- plogis(sweep(XA %*% B4 + AE, 2, al, "+"))
truth <- cbind(P4[, 1], P4[, 2], p11f(P4[, 1], P4[, 2], lor)); colnames(truth) <- c("dep", "anx", "cadi")
ai <- match(d$district_code, D$district_code); stopifnot(!anyNA(ai))
p1 <- P4[ai, 1]; p2 <- P4[ai, 2]; q11 <- p11f(p1, p2, lor); uu <- runif(nrow(d))
cell <- ifelse(uu < q11, 1L, ifelse(uu < p1, 2L, ifelse(uu < p1 + p2 - q11, 3L, 4L)))
d$dep <- as.integer(cell %in% 1:2); d$anx <- as.integer(cell %in% c(1, 3)); d$cadi <- d$dep * d$anx
