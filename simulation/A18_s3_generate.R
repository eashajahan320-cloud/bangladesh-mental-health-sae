# A18_s3_generate.R - data generation for scenario S3 ("misspecified"), sourced by A18_simulation.R.
# No fitted model matches this process:
#  (i)  individual heterogeneity: each woman's logit risk uses her own covariates and the real-data adjusted
#       log odds ratios (A03, survey-weighted logistic models), so risk varies within clusters;
#  (ii) district effects follow an exponential Gaussian process on district centroids (range 150 km) plus an
#       iid part (not an ICAR/BYM2 field), partially shared between outcomes (correlation 0.5), SD 0.5 (logit);
#       the district covariates used by the models have no effect;
#  (iii) cluster effects are a scale mixture of bivariate normals (heavier tails than the models assume),
#       with the covariance and the depression-anxiety odds ratio of M5.
# Truth: for each district and residence u, the survey-weighted mean over the district's sampled women of their
# risk with residence set to u, integrated over the cluster-effect distribution; urban and rural are then
# combined with the census urban share (the same estimand definition as the models).
fits <- readRDS(file.path(MOD, "svyglm_adjusted.rds"))
tt <- lapply(fits[c("dep", "anx")], function(f) delete.response(terms(f)))
mmx <- function(dd, k) model.matrix(tt[[k]], model.frame(tt[[k]], dd, xlev = fits[[k]]$xlevels))
bet <- lapply(fits[c("dep", "anx")], coef)
stopifnot(nrow(mmx(d, "dep")) == nrow(d))
dU <- d; dU$residence <- factor("Urban", levels(d$residence)); dR <- d; dR$residence <- factor("Rural", levels(d$residence))
ETA <- list(obs = sapply(c("dep", "anx"), function(k) as.vector(mmx(d, k) %*% bet[[k]])),
            U = sapply(c("dep", "anx"), function(k) as.vector(mmx(dU, k) %*% bet[[k]])),
            R = sapply(c("dep", "anx"), function(k) as.vector(mmx(dR, k) %*% bet[[k]])))
# cluster effects: mixture 0.8 N(0, s1^2 S) + 0.2 N(0, s2^2 S), s2 = 2 s1, overall covariance S (as in M5)
pm <- c(0.8, 0.2); sm <- c(1, 2) / sqrt(0.8 + 0.2 * 4)
gq <- gh(12); GX3 <- as.matrix(expand.grid(gq$x, gq$x)); GW3 <- as.vector(outer(gq$w, gq$w))
NOD <- rbind(GX3 %*% t(Lc) * sm[1], GX3 %*% t(Lc) * sm[2]); WN <- c(GW3 * pm[1], GW3 * pm[2])   # integration nodes
# intercept shift so that the national weighted prevalence (district effects 0) matches the real data
emean <- function(eta, e) as.vector(plogis(outer(eta, e, "+")) %*% WN)
T0 <- read.csv(file.path(TAB, "T0_national_prevalence.csv")); target <- T0$prev[1:2] / 100
shift <- sapply(1:2, function(k) uniroot(function(c0) weighted.mean(emean(ETA$obs[, k] + c0, NOD[, k]), d$wt) - target[k], c(-3, 3))$root)
# district effects: exponential GP on centroids + iid, partially shared
map <- readRDS(file.path(CLN, "district_map.rds")); map <- map[order(map$area_id), ]
cen <- sf::st_coordinates(sf::st_centroid(sf::st_transform(sf::st_geometry(map), 32646))) / 1000
Rg <- exp(-as.matrix(dist(cen)) / 150); Lg <- t(chol(Rg + diag(1e-8, N)))
fld <- function() sqrt(0.7) * as.vector(Lg %*% rnorm(N)) + sqrt(0.3) * rnorm(N)
z0 <- fld(); AE <- 0.5 * cbind(sqrt(0.5) * z0 + sqrt(0.5) * fld(), sqrt(0.5) * z0 + sqrt(0.5) * fld())
AE <- sweep(AE, 2, colMeans(AE))
# truth
truth <- t(sapply(1:N, function(i) {
  k <- which(d$district_code == D$district_code[i]); wk <- d$wt[k] / sum(d$wt[k]); out <- 0
  for (u in c("U", "R")) {
    r1 <- plogis(outer(ETA[[u]][k, 1] + shift[1] + AE[i, 1], NOD[, 1], "+")); r2 <- plogis(outer(ETA[[u]][k, 2] + shift[2] + AE[i, 2], NOD[, 2], "+"))
    m <- c(sum(wk * (r1 %*% WN)), sum(wk * (r2 %*% WN)), sum(wk * (p11f(r1, r2, lor) %*% WN)))
    out <- out + (if (u == "U") CD$qurb[i] else 1 - CD$qurb[i]) * m }
  out }))
colnames(truth) <- c("dep", "anx", "cadi")
# simulate every woman
comp <- ifelse(runif(CD$C) < pm[1], sm[1], sm[2])
ec <- (matrix(rnorm(2 * CD$C), CD$C) %*% t(Lc)) * comp
ai <- match(d$district_code, D$district_code)
p1 <- plogis(ETA$obs[, 1] + shift[1] + AE[ai, 1] + ec[cl_of, 1]); p2 <- plogis(ETA$obs[, 2] + shift[2] + AE[ai, 2] + ec[cl_of, 2])
q11 <- p11f(p1, p2, lor); uu <- runif(nrow(d))
cell <- ifelse(uu < q11, 1L, ifelse(uu < p1, 2L, ifelse(uu < p1 + p2 - q11, 3L, 4L)))
d$dep <- as.integer(cell %in% 1:2); d$anx <- as.integer(cell %in% c(1, 3)); d$cadi <- d$dep * d$anx
