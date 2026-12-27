# A25 - diagnostics added in response to the external review of the thesis
#  (1) variability of the sampling weights within district x residence strata, and the effect of ignoring
#      them within strata (the cluster-level model M5 does not use the weights in its likelihood);
#  (2) benchmarking of M5 against design-based estimates for urban and rural women nationally;
#  (3) the shared-variance fraction recomputed with the empirical covariance of the shared and specific
#      district components included;
#  (4) scenario S3: how much the sample-composition target differs from a population target, and the
#      coverage of M5 intervals if the truth is perturbed by that composition error.
source("A00_setup.R"); suppressPackageStartupMessages({ library(posterior) })
set.seed(2025)
OUTF <- file.path(TAB, "S10_review_diagnostics.csv"); RES <- list()
add <- function(section, quantity, value) RES[[length(RES) + 1]] <<- data.frame(section, quantity, value)

d  <- load_sample("main")
D  <- readRDS(file.path(MOD, "direct_district.rds"))$D; N <- nrow(D)
SD <- readRDS(file.path(MOD, "stan_data_main.rds")); CD <- SD$cluster
TP <- readRDS(file.path(MOD, "target_population.rds")); w <- TP$target_pop[match(D$district_code, TP$district_code)]
qurb <- CD$qurb

# ---------------- (1) weights within district x residence strata ----------------
d$stratum <- interaction(d$district_code, d$residence, drop = TRUE)
ST <- d |> group_by(district_code, residence) |>
  summarise(n = n(), n_cl = n_distinct(cluster), cv_w = sd(wt) / mean(wt),
            kish = mean(wt^2) / mean(wt)^2,
            across(c(dep, anx, cadi), list(w = ~ weighted.mean(.x, wt), u = ~ mean(.x))), .groups = "drop")
cat("strata:", nrow(ST), "\n")
cat("CV of weights within strata: median", round(median(ST$cv_w), 3), "IQR", round(quantile(ST$cv_w, c(.25, .75)), 3),
    "max", round(max(ST$cv_w), 3), "\n")
cat("Kish weighting effect within strata: median", round(median(ST$kish), 3), "max", round(max(ST$kish), 3), "\n")
add("weights", "n_strata", nrow(ST))
add("weights", "cv_w_median", median(ST$cv_w)); add("weights", "cv_w_p25", quantile(ST$cv_w, .25))
add("weights", "cv_w_p75", quantile(ST$cv_w, .75)); add("weights", "cv_w_max", max(ST$cv_w))
add("weights", "kish_median", median(ST$kish)); add("weights", "kish_p90", quantile(ST$kish, .9)); add("weights", "kish_max", max(ST$kish))
# overall (national) weighting effect for comparison
add("weights", "kish_national", mean(d$wt^2) / mean(d$wt)^2)

# district estimates: weighted direct vs "unweighted within strata, census urban share between strata"
for (y in c("dep", "anx", "cadi")) {
  u <- ST |> mutate(q = qurb[match(district_code, D$district_code)],
                    sh = ifelse(residence == "Urban", q, 1 - q)) |>
    group_by(district_code) |> summarise(ps_u = sum(sh * .data[[paste0(y, "_u")]]) / sum(sh),
                                          ps_w = sum(sh * .data[[paste0(y, "_w")]]) / sum(sh), .groups = "drop")
  k <- match(D$district_code, u$district_code)
  dw <- D[[paste0(y, "_p")]]; se <- D[[paste0(y, "_se")]]
  diff_wu <- 100 * abs(u$ps_u[k] - u$ps_w[k])          # effect of ignoring weights within strata only
  diff_dir <- 100 * abs(u$ps_u[k] - dw)                # vs the full weighted direct estimate
  cat(y, ": |unweighted-within-strata - weighted-within-strata| (pp) median", round(median(diff_wu), 3),
      "max", round(max(diff_wu), 3), "| vs direct SE: median ratio", round(median(diff_wu / (100 * se), na.rm = TRUE), 3), "\n")
  add(paste0("weights_", y), "absdiff_pp_median", median(diff_wu)); add(paste0("weights_", y), "absdiff_pp_p90", quantile(diff_wu, .9))
  add(paste0("weights_", y), "absdiff_pp_max", max(diff_wu))
  add(paste0("weights_", y), "absdiff_over_directSE_median", median(diff_wu / (100 * se), na.rm = TRUE))
  add(paste0("weights_", y), "absdiff_over_directSE_p90", quantile(diff_wu / (100 * se), .9, na.rm = TRUE))
  add(paste0("weights_", y), "absdiff_vsdirect_pp_median", median(diff_dir))
}
# urban share: weighted sample share vs census share by district
sh_w <- d |> group_by(district_code) |> summarise(s = weighted.mean(residence == "Urban", wt))
dd <- 100 * abs(sh_w$s[match(D$district_code, sh_w$district_code)] - qurb)
cat("urban share: |weighted sample - census| (pp) median", round(median(dd), 1), "max", round(max(dd), 1), "\n")
add("urban_share", "absdiff_pp_median", median(dd)); add("urban_share", "absdiff_pp_max", max(dd))

# ---------------- (2) M5 urban and rural national prevalence vs design-based ----------------
f5 <- readRDS(file.path(MOD, "fit_M5_main.rds")); A <- as_draws_matrix(f5$draws)
sel <- sort(sample(nrow(A), 1000))
gh <- function(n) { i <- seq_len(n - 1); J <- matrix(0, n, n); J[cbind(i, i + 1)] <- sqrt(i / 2); J[cbind(i + 1, i)] <- sqrt(i / 2)
  e <- eigen(J, symmetric = TRUE); list(x = sqrt(2) * e$values, w = e$vectors[1, ]^2) }
p11f <- function(p1, p2, lor) { psi <- exp(lor); Aa <- 1 + (p1 + p2) * (psi - 1)
  (Aa - sqrt(Aa^2 - 4 * psi * (psi - 1) * p1 * p2)) / (2 * (psi - 1)) }
g <- gh(12); GX <- as.matrix(expand.grid(g$x, g$x)); GW <- as.vector(outer(g$w, g$w))
K <- ncol(CD$X); X <- CD$X
gv <- function(s, v) as.numeric(A[s, v])
UR <- array(NA, c(length(sel), 2, 3))   # draw x (rural, urban) x outcome
PD <- array(NA, c(length(sel), N, 2, 3)) # draw x district x (rural, urban) x outcome
for (t in seq_along(sel)) { s <- sel[t]
  a <- gv(s, c("a[1]", "a[2]")); bu <- gv(s, c("bu[1]", "bu[2]"))
  B <- sapply(1:2, function(k) gv(s, sprintf("b[%d,%d]", 1:K, k))); B <- matrix(B, K, 2)
  ae <- cbind(gv(s, sprintf("area_eff[%d,1]", 1:N)), gv(s, sprintf("area_eff[%d,2]", 1:N)))
  tau <- gv(s, c("tau_c[1]", "tau_c[2]")); rc <- gv(s, "cor_cluster"); lor <- gv(s, "lor")
  L <- t(chol(diag(tau) %*% matrix(c(1, rc, rc, 1), 2) %*% diag(tau))); E <- GX %*% t(L)
  lin <- X %*% B + ae
  for (u in 0:1) {
    P <- t(sapply(1:N, function(i) { r1 <- plogis(a[1] + bu[1] * u + lin[i, 1] + E[, 1]); r2 <- plogis(a[2] + bu[2] * u + lin[i, 2] + E[, 2])
      c(sum(GW * r1), sum(GW * r2), sum(GW * p11f(r1, r2, lor))) }))
    PD[t, , u + 1, ] <- P
    wu <- w * (if (u == 1) qurb else 1 - qurb)
    UR[t, u + 1, ] <- colSums(P * wu) / sum(wu)
  }
}
des <- des_of(d)
for (k in 1:3) { y <- c("dep", "anx", "cadi")[k]
  db <- svyby(as.formula(paste0("~", y)), ~residence, des, svymean)
  for (u in c("Rural", "Urban")) { j <- ifelse(u == "Urban", 2, 1); m <- 100 * UR[, j, k]
    est <- 100 * coef(db)[u]; se <- 100 * SE(db)[match(u, db$residence)]
    cat(y, u, ": M5", round(median(m), 2), "[", round(quantile(m, c(.025, .975)), 2), "] | direct", round(est, 2),
        "[", round(est - 1.96 * se, 2), round(est + 1.96 * se, 2), "]\n")
    add(paste0("bench_", y, "_", u), "m5_med", median(m)); add(paste0("bench_", y, "_", u), "m5_lo", quantile(m, .025))
    add(paste0("bench_", y, "_", u), "m5_hi", quantile(m, .975)); add(paste0("bench_", y, "_", u), "direct", est)
    add(paste0("bench_", y, "_", u), "direct_lo", est - 1.96 * se); add(paste0("bench_", y, "_", u), "direct_hi", est + 1.96 * se) } }

# district prevalence if the urban and rural predictions were combined with the weighted BDHS urban share
# instead of the census share
sw <- sh_w$s[match(D$district_code, sh_w$district_code)]
for (k in 1:3) { y <- c("dep", "anx", "cadi")[k]
  pc <- sweep(PD[, , 2, k], 2, qurb, "*") + sweep(PD[, , 1, k], 2, 1 - qurb, "*")
  ps <- sweep(PD[, , 2, k], 2, sw, "*") + sweep(PD[, , 1, k], 2, 1 - sw, "*")
  dd2 <- 100 * abs(apply(ps, 2, median) - apply(pc, 2, median)); rr <- dd2 / (100 * apply(pc, 2, sd))
  cat(y, ": |census-share - BDHS-share district prevalence| (pp) median", round(median(dd2), 3), "max", round(max(dd2), 3),
      "| / posterior SD median", round(median(rr), 3), "max", round(max(rr), 3), "\n")
  add(paste0("ushare_", y), "absdiff_pp_median", median(dd2)); add(paste0("ushare_", y), "absdiff_pp_max", max(dd2))
  add(paste0("ushare_", y), "over_sd_median", median(rr)); add(paste0("ushare_", y), "over_sd_max", max(rr)) }
big <- order(-dd)[1:5]; print(data.frame(district = D$district_bbs[big], census = round(100 * qurb[big], 1), bdhs = round(100 * sw[big], 1)))

# ---------------- (3) shared fraction with covariance ----------------
phi <- unclass(A[, paste0("phi[", 1:N, "]")]); dl <- as.numeric(A[, "delta"])
ae1 <- unclass(A[, paste0("area_eff[", 1:N, ",1]")]); ae2 <- unclass(A[, paste0("area_eff[", 1:N, ",2]")])
decomp <- function(sh, sp) {
  vs <- apply(sh, 1, var); vp <- apply(sp, 1, var); tot <- sh + sp
  cv <- sapply(seq_len(nrow(sh)), function(s) cov(sh[s, ], sp[s, ])); vt <- apply(tot, 1, var)
  list(F = vs / (vs + vp), Fcov = (vs + cv) / vt, r = cv / sqrt(vs * vp)) }
for (y in c("dep", "anx")) {
  o <- if (y == "dep") decomp(dl * phi, ae1 - dl * phi) else decomp(phi / dl, ae2 - phi / dl)
  q <- function(x) round(100 * c(median(x), quantile(x, c(.025, .975))), 1)
  cat(y, ": F (thesis)", q(o$F), "| F incl. covariance", q(o$Fcov), "| corr(shared, specific)",
      round(c(median(o$r), quantile(o$r, c(.025, .975))), 2), "\n")
  add(paste0("shared_", y), "F_med", median(o$F)); add(paste0("shared_", y), "Fcov_med", median(o$Fcov))
  add(paste0("shared_", y), "Fcov_lo", quantile(o$Fcov, .025)); add(paste0("shared_", y), "Fcov_hi", quantile(o$Fcov, .975))
  add(paste0("shared_", y), "r_med", median(o$r)); add(paste0("shared_", y), "r_lo", quantile(o$r, .025)); add(paste0("shared_", y), "r_hi", quantile(o$r, .975))
}

# ---------------- (4) S3: sample-composition target vs population target ----------------
# Risk of each woman from her covariates (district effects 0), integrated over the S3 cluster-effect mixture;
# the design-based SE of its district mean measures how far the sample-composition truth can sit from the
# district population mean of the same risk.
src <- readRDS(file.path(MOD, "fit_M5_main.rds")); med <- function(v) median(src$draws[[v]])
tau <- c(med("tau_c[1]"), med("tau_c[2]")); rc <- med("cor_cluster"); lor0 <- med("lor")
Lc <- t(chol(diag(tau) %*% matrix(c(1, rc, rc, 1), 2) %*% diag(tau)))
fits <- readRDS(file.path(MOD, "svyglm_adjusted.rds"))
tt <- lapply(fits[c("dep", "anx")], function(f) delete.response(terms(f)))
mmx <- function(dd, k) model.matrix(tt[[k]], model.frame(tt[[k]], dd, xlev = fits[[k]]$xlevels))
ETA <- sapply(c("dep", "anx"), function(k) as.vector(mmx(d, k) %*% coef(fits[[k]])))
pm <- c(0.8, 0.2); sm <- c(1, 2) / sqrt(0.8 + 0.2 * 4)
gq <- gh(12); GX3 <- as.matrix(expand.grid(gq$x, gq$x)); GW3 <- as.vector(outer(gq$w, gq$w))
NOD <- rbind(GX3 %*% t(Lc) * sm[1], GX3 %*% t(Lc) * sm[2]); WN <- c(GW3 * pm[1], GW3 * pm[2])
emean <- function(eta, e) as.vector(plogis(outer(eta, e, "+")) %*% WN)
T0 <- read.csv(file.path(TAB, "T0_national_prevalence.csv")); target <- T0$prev[1:2] / 100
shift <- sapply(1:2, function(k) uniroot(function(c0) weighted.mean(emean(ETA[, k] + c0, NOD[, k]), d$wt) - target[k], c(-3, 3))$root)
r1 <- plogis(outer(ETA[, 1] + shift[1], NOD[, 1], "+")); r2 <- plogis(outer(ETA[, 2] + shift[2], NOD[, 2], "+"))
d$r_dep <- as.vector(r1 %*% WN); d$r_anx <- as.vector(r2 %*% WN); d$r_cadi <- as.vector(p11f(r1, r2, lor0) %*% WN)
des <- des_of(d)
SIM <- file.path(MOD, "sim"); fs <- list.files(SIM, "^rep_S3_\\d+\\.rds$", full.names = TRUE)
S3 <- do.call(rbind, lapply(fs, function(f) readRDS(f)$summ)) |> filter(model == "M5")
for (y in c("dep", "anx", "cadi")) {
  cb <- svyby(as.formula(paste0("~r_", y)), ~district_code, des, svymean)
  rel <- (SE(cb) / coef(cb))[match(D$district_code, cb$district_code)]     # relative composition SE
  s <- S3 |> filter(outcome == y) |> mutate(rel = rel[area], se_comp = rel * truth, sd_post = (hi - lo) / 3.92)
  ratio <- s$se_comp / s$sd_post
  cov_sample <- mean(s$lo <= s$truth & s$truth <= s$hi)
  cov_pop <- mean(replicate(200, { tp <- s$truth + rnorm(nrow(s), 0, s$se_comp); mean(s$lo <= tp & tp <= s$hi) }))
  cat("S3", y, ": composition SE / M5 posterior SD median", round(median(ratio), 3), "p90", round(quantile(ratio, .9), 3),
      "| coverage vs sample target", round(100 * cov_sample, 1), "| vs perturbed population target", round(100 * cov_pop, 1), "\n")
  add(paste0("s3_", y), "ratio_med", median(ratio)); add(paste0("s3_", y), "ratio_p90", quantile(ratio, .9))
  add(paste0("s3_", y), "cov_sample", 100 * cov_sample); add(paste0("s3_", y), "cov_pop", 100 * cov_pop)
}
write.csv(do.call(rbind, RES), OUTF, row.names = FALSE)
write.csv(ST, file.path(TAB, "S10b_weights_by_stratum.csv"), row.names = FALSE)
cat("written", OUTF, "\n")
