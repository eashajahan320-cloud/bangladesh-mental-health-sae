# A18c - refit of non-converged simulation fits (pre-specified rule: max R-hat > 1.05 or any divergence
# -> refit that model with 4 chains, 2000 iterations, adapt_delta 0.99 and a new seed). Same simulated data (same seed).
# usage: Rscript A18c_sim_refit.R <scenario> <replicate> <model e.g. M2_cadi>
# (based on A18) simulation-based validation (design-based, known truth).
# usage: Rscript A18_simulation.R <scenario S1|S2> <replicate>
# The real BDHS 2022 sample design is kept fixed (same 674 clusters, same women, weights, strata, urban/rural).
# In each replicate new true district effects are drawn, outcomes are simulated for every woman, and the
# direct estimator, M2 (FH BYM2, per outcome), M5-sep and M5 are refitted and compared with the known truth.
#   S1 "shared geography":      truth from the M5 structure (shared BYM2 + small specific effects), M5 posterior medians
#   S2 "independent geography": truth from the M5-sep structure (independent BYM2 per outcome), M5-sep posterior medians
source("A00_setup.R"); suppressPackageStartupMessages({ library(rstan); library(posterior) })
args <- commandArgs(TRUE); scen <- args[1]; r <- as.integer(args[2]); mref <- args[3]
SIM <- file.path(MOD, "sim"); dir.create(SIM, showWarnings = FALSE)
outf <- file.path(SIM, sprintf("rep_%s_%03d.rds", scen, r))
stopifnot(file.exists(outf)); OLD <- readRDS(outf)
set.seed(100000 * match(scen, c("S1", "S2", "S3", "S4")) + r)
iter <- 2000; chains <- 4
rstan_options(auto_write = TRUE)

SD <- readRDS(file.path(MOD, "stan_data_main.rds")); CD <- SD$cluster; N <- CD$N
G  <- readRDS(file.path(MOD, "graph_stan.rds"))
D  <- readRDS(file.path(MOD, "direct_district.rds"))$D
TP <- readRDS(file.path(MOD, "target_population.rds")); w <- TP$target_pop[match(D$district_code, TP$district_code)]
d  <- load_sample("main"); d$row <- seq_len(nrow(d))
cl_of <- match(d$cluster, CD$cluster_id); stopifnot(!anyNA(cl_of))

# ---- true parameters -------------------------------------------------------------------------
src <- readRDS(file.path(MOD, ifelse(scen == "S2", "fit_M5sep_main.rds", "fit_M5_main.rds")))
med <- function(v) median(src$draws[[v]])
a <- c(med("a[1]"), med("a[2]")); bu <- c(med("bu[1]"), med("bu[2]"))
B <- sapply(1:2, function(k) sapply(1:CD$K, function(j) med(sprintf("b[%d,%d]", j, k))))
lor <- med("lor"); tau <- c(med("tau_c[1]"), med("tau_c[2]")); rc <- med("cor_cluster")
Lc <- t(chol(diag(tau) %*% matrix(c(1, rc, rc, 1), 2) %*% diag(tau)))       # lower Cholesky of cluster covariance

p11f <- function(p1, p2, lor) { psi <- exp(lor); A <- 1 + (p1 + p2) * (psi - 1)
  (A - sqrt(A^2 - 4 * psi * (psi - 1) * p1 * p2)) / (2 * (psi - 1)) }
gh <- function(n) { i <- seq_len(n - 1); J <- matrix(0, n, n); J[cbind(i, i + 1)] <- sqrt(i / 2); J[cbind(i + 1, i)] <- sqrt(i / 2)
  e <- eigen(J, symmetric = TRUE); list(x = sqrt(2) * e$values, w = e$vectors[1, ]^2) }
if (scen == "S4") { source("A18_s4_generate.R", local = TRUE) } else if (scen == "S3") {
  source("A18_s3_generate.R", local = TRUE)
} else {
# ICAR draw (unscaled, sum-to-zero) from the eigen-decomposition of the graph Laplacian
Q <- matrix(0, N, N); Q[cbind(G$node1, G$node2)] <- -1; Q[cbind(G$node2, G$node1)] <- -1; diag(Q) <- -rowSums(Q)
eQ <- eigen(Q, symmetric = TRUE); keep <- eQ$values > 1e-8
ricar <- function() as.vector(eQ$vectors[, keep] %*% (rnorm(sum(keep)) / sqrt(eQ$values[keep])))
bym2 <- function(s, rho) s * (sqrt(1 - rho) * rnorm(N) + sqrt(rho / G$scale) * ricar())
if (scen == "S1") {
  phi <- bym2(med("sig_s[1]"), med("rho_s[1]")); dl <- med("delta")
  AE <- cbind(dl * phi + med("sig_k[1]") * rnorm(N), phi / dl + med("sig_k[2]") * rnorm(N))
} else {
  AE <- cbind(bym2(med("sig_k[1]"), med("rho_k[1,1]")), bym2(med("sig_k[2]"), med("rho_k[1,2]")))
}
LIN <- CD$X %*% B + AE

p11f <- function(p1, p2, lor) { psi <- exp(lor); A <- 1 + (p1 + p2) * (psi - 1)
  (A - sqrt(A^2 - 4 * psi * (psi - 1) * p1 * p2)) / (2 * (psi - 1)) }
# true district prevalence: same estimand as the models (cluster effects integrated, census urban share)
gh <- function(n) { i <- seq_len(n - 1); J <- matrix(0, n, n); J[cbind(i, i + 1)] <- sqrt(i / 2); J[cbind(i + 1, i)] <- sqrt(i / 2)
  e <- eigen(J, symmetric = TRUE); list(x = sqrt(2) * e$values, w = e$vectors[1, ]^2) }
g <- gh(20); GX <- as.matrix(expand.grid(g$x, g$x)); GW <- as.vector(outer(g$w, g$w)); E <- GX %*% t(Lc)
truth <- t(sapply(1:N, function(i) { s <- 0
  for (u in 0:1) { r1 <- plogis(a[1] + bu[1] * u + LIN[i, 1] + E[, 1]); r2 <- plogis(a[2] + bu[2] * u + LIN[i, 2] + E[, 2])
    s <- s + ifelse(u == 1, CD$qurb[i], 1 - CD$qurb[i]) * c(sum(GW * r1), sum(GW * r2), sum(GW * p11f(r1, r2, lor))) }
  s }))
colnames(truth) <- c("dep", "anx", "cadi")

# ---- simulate outcomes for every woman ---------------------------------------------------------
ec <- matrix(rnorm(2 * CD$C), CD$C) %*% t(Lc)
p1 <- plogis(a[1] + bu[1] * CD$urban + LIN[CD$area, 1] + ec[, 1]); p2 <- plogis(a[2] + bu[2] * CD$urban + LIN[CD$area, 2] + ec[, 2])
q11 <- p11f(p1, p2, lor); PR <- cbind(q11, p1 - q11, p2 - q11, 1 - p1 - p2 + q11)
d$dep <- 0L; d$anx <- 0L
for (c in seq_len(CD$C)) {
  idx <- d$row[cl_of == c]; cell <- sample(rep(1:4, rmultinom(1, length(idx), PR[c, ])))
  d$dep[idx] <- as.integer(cell %in% 1:2); d$anx[idx] <- as.integer(cell %in% c(1, 3))
}
d$cadi <- d$dep * d$anx
}
Ysim <- t(sapply(seq_len(CD$C), function(c) { k <- cl_of == c
  c(sum(d$dep[k] & d$anx[k]), sum(d$dep[k] & !d$anx[k]), sum(!d$dep[k] & d$anx[k]), sum(!d$dep[k] & !d$anx[k])) }))

# ---- direct estimates (survey-weighted, same design) ------------------------------------------
des <- des_of(d)
s <- svyby(~dep + anx + cadi, ~district_code, des, svymean, covmat = TRUE)
s <- s[match(D$district_code, s$district_code), ]; V <- diag(vcov(s)); kk <- length(V) / 3
DIR <- list(est = as.matrix(s[, c("dep", "anx", "cadi")]), var = matrix(V, ncol = 3))
colnames(DIR$var) <- colnames(DIR$est)

# ---- refit one model ---------------------------------------------------------------------
f_fit <- function(sm, dat, pars) sampling(sm, data = dat, chains = chains, iter = iter, warmup = iter / 2, cores = 2, seed = r + 5000,
  control = list(adapt_delta = 0.99, max_treedepth = 14), refresh = 0, pars = pars)
dg <- function(fit, m) { sp <- get_sampler_params(fit, inc_warmup = FALSE); su <- summary(fit)$summary
  data.frame(model = m, max_rhat = max(su[, "Rhat"], na.rm = TRUE), divergences = sum(sapply(sp, function(x) sum(x[, "divergent__"])))) }
nat_true <- colSums(truth * w) / sum(w)
mk <- function(m, y, X) { nat <- as.vector(X %*% w / sum(w))
  data.frame(model = m, outcome = y, area = 1:N, truth = truth[, y], est = apply(X, 2, median), lo = apply(X, 2, quantile, .025),
             hi = apply(X, 2, quantile, .975), exceed = colMeans(X > nat), true_high = truth[, y] > nat_true[y], scenario = scen, rep = r) }
stopifnot(isTRUE(all.equal(OLD$summ$truth[OLD$summ$model == "Direct"], as.vector(truth[, c("dep", "anx", "cadi")]))))  # same simulated truth
if (startsWith(mref, "M2_")) {
  y <- sub("M2_", "", mref); dat <- SD$area$uni[[y]]; dat$spatial <- 1L
  dat$phat <- DIR$est[, y]; dat$vhat <- DIR$var[, y]; dat$has_v <- as.integer(dat$vhat > 0)
  f <- f_fit(stan_model("stan/area_uni.stan", isystem = "stan"), dat, "p"); new <- list(mk("M2", y, as.matrix(f, pars = "p"))); keep <- !(OLD$summ$model == "M2" & OLD$summ$outcome == y)
} else {
  dat <- CD; dat$y <- Ysim; dat$shared_model <- as.integer(mref == "M5"); dat$cluster_id <- NULL
  f <- f_fit(stan_model("stan/cluster_biv.stan", isystem = "stan"), dat, "prev"); P <- as.matrix(f, pars = "prev")
  new <- lapply(1:3, function(k) mk(mref, c("dep", "anx", "cadi")[k], P[, paste0("prev[", 1:N, ",", k, "]")])); keep <- OLD$summ$model != mref
}
d2 <- dg(f, mref); print(d2)
OLD$summ <- rbind(OLD$summ[keep, ], do.call(rbind, new))
od <- OLD$diag[OLD$diag$model != mref, ]; od$refit <- if (is.null(od$refit)) FALSE else od$refit; OLD$diag <- rbind(od, transform(d2, refit = TRUE))
saveRDS(OLD, outf); cat("refit saved:", scen, r, mref, "\n")
