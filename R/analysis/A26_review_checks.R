# A26 - review checks on the real data: weighted M5 (pseudo-likelihood), M5 with BYM2 outcome-specific components,
# posterior predictive check of the four cells, and credible intervals for the numbers of affected women.
# usage: Rscript A26_review_checks.R fit <ppc|weighted|specbym2>   |   Rscript A26_review_checks.R summary
source("A00_setup.R"); suppressPackageStartupMessages({ library(rstan); library(posterior); library(dplyr) })
args <- commandArgs(TRUE)
SD <- readRDS(file.path(MOD, "stan_data_main.rds"))
if (args[1] == "fit") {
  v <- args[2]; dat <- SD$cluster
  d <- load_sample("main"); cw <- d |> group_by(cluster) |> summarise(w = mean(wt), .groups = "drop")
  wt <- cw$w[match(dat$cluster_id, cw$cluster)]; stopifnot(!anyNA(wt)); wt <- wt / mean(wt)
  dat$cluster_id <- NULL; dat$shared_model <- 1L
  dat$wt <- if (v == "weighted") wt else rep(1, dat$C)
  dat$spec_spatial <- as.integer(v == "specbym2")
  iter <- as.integer(Sys.getenv("ITER", "4000"))
  rstan_options(auto_write = TRUE); sm <- stan_model("stan/cluster_biv_ext.stan", isystem = "stan")
  pars <- c("a", "bu", "b", "lor", "tau_c", "cor_cluster", "sig_s", "rho_s", "delta", "sig_k", "phi", "area_eff", "prev",
            if (v == "specbym2") "rho_k", if (v == "ppc") c("yrep_tot", "yrep_dist"))
  t0 <- Sys.time()
  fit <- sampling(sm, data = dat, chains = 4, iter = iter, warmup = iter / 2, cores = 2, seed = 20261023,
                  control = list(adapt_delta = 0.95, max_treedepth = 12), refresh = 0, pars = pars)
  dr <- as_draws_df(fit)
  vv <- setdiff(variables(dr), grep("yrep", variables(dr), value = TRUE))
  allv <- summarise_draws(subset_draws(dr, variable = vv), "rhat", "ess_bulk")
  sp <- get_sampler_params(fit, inc_warmup = FALSE)
  diag <- data.frame(variant = v, minutes = round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1),
                     max_rhat = max(allv$rhat, na.rm = TRUE), min_ess_bulk = min(allv$ess_bulk, na.rm = TRUE),
                     divergences = sum(sapply(sp, function(x) sum(x[, "divergent__"]))))
  print(diag)
  saveRDS(list(draws = dr, diag = diag, wt = dat$wt), file.path(MOD, paste0("fit_review_", v, ".rds")))
} else {
  D <- readRDS(file.path(MOD, "direct_district.rds"))$D
  tp <- readRDS(file.path(MOD, "target_population.rds"))
  tpop <- tp$target_pop[match(D$district_code, tp$district_code)]; stopifnot(!anyNA(tpop))
  N <- nrow(D); out <- list(); if (!is.null(D$area_id)) stopifnot(all(D$area_id == seq_len(N)))
  pm <- function(dr, k) as.matrix(as_draws_matrix(subset_draws(dr, variable = paste0("prev[", 1:N, ",", k, "]"))))
  exc <- function(P) { nat <- as.vector(P %*% tpop) / sum(tpop); colMeans(P > nat) }
  cls <- function(e) ifelse(e > 0.8, "H", ifelse(e < 0.2, "L", "U"))
  shfrac <- function(dr) {
    ph <- as.matrix(as_draws_matrix(subset_draws(dr, variable = paste0("phi[", 1:N, "]"))))
    de <- dr$delta
    sapply(1:2, function(k) {
      ae <- as.matrix(as_draws_matrix(subset_draws(dr, variable = paste0("area_eff[", 1:N, ",", k, "]"))))
      sh <- ph * (if (k == 1) de else 1 / de); sp <- ae - sh
      f <- apply(sh, 1, var) / (apply(sh, 1, var) + apply(sp, 1, var)); quantile(f, c(.5, .025, .975))
    })
  }
  M0 <- readRDS(file.path(MOD, "fit_M5_main.rds"))$draws
  P0 <- lapply(1:3, function(k) pm(M0, k)); E0 <- lapply(P0, exc)
  # (a) exceedance check against the thesis classification
  gj <- try(sf::st_drop_geometry(sf::st_read("../../Analysis_results/ArcGIS/BD_district_mental_health_SAE.geojson", quiet = TRUE)), silent = TRUE)
  if (!inherits(gj, "try-error")) {
    m <- match(D$district_code, gj$pcode)
    if (!anyNA(m)) for (k in 1:3) { nm <- c("dep", "anx", "cad")[k]
      cat(sprintf("exceedance vs thesis (%s): max abs diff %.3f, classes agree %d/64\n", nm,
                  max(abs(E0[[k]] - gj[[paste0(nm, "_exc")]][m])), sum(cls(E0[[k]]) == substr(gj[[paste0(nm, "_cls")]][m], 1, 1)))) }
  }
  # (b) numbers of women with CAD, with credible intervals
  hb <- which(E0[[3]] > 0.8)
  cnt_hb <- as.vector(P0[[3]][, hb] %*% tpop[hb]); cnt_all <- as.vector(P0[[3]] %*% tpop)
  q <- function(x) sprintf("%s (%s to %s)", format(round(median(x), -2), big.mark = ","), format(round(quantile(x, .025), -2), big.mark = ","), format(round(quantile(x, .975), -2), big.mark = ","))
  cat("high-burden CAD districts:", length(hb), "\nwomen with CAD in them:", q(cnt_hb), "\nall women with CAD:", q(cnt_all),
      "\nshare in high-burden districts:", sprintf("%.0f%% (%.0f to %.0f)", 100*median(cnt_hb/cnt_all), 100*quantile(cnt_hb/cnt_all, .025), 100*quantile(cnt_hb/cnt_all, .975)), "\n")
  dist_cnt <- data.frame(district = D$district_code, area_id = seq_len(N), cad_women_med = round(apply(P0[[3]], 2, median) * tpop, -2),
                         cad_women_lo = round(apply(P0[[3]], 2, quantile, .025) * tpop, -2), cad_women_hi = round(apply(P0[[3]], 2, quantile, .975) * tpop, -2))
  write.csv(dist_cnt, file.path(TAB, "S11_cad_women_by_district.csv"), row.names = FALSE)
  # (c) sensitivity fits
  cmp <- function(v) {
    f <- readRDS(file.path(MOD, paste0("fit_review_", v, ".rds"))); dr <- f$draws; print(f$diag)
    P1 <- lapply(1:3, function(k) pm(dr, k)); E1 <- lapply(P1, exc)
    r <- do.call(rbind, lapply(1:3, function(k) {
      m0 <- apply(P0[[k]], 2, median); m1 <- apply(P1[[k]], 2, median); n0 <- as.vector(P0[[k]] %*% tpop)/sum(tpop); n1 <- as.vector(P1[[k]] %*% tpop)/sum(tpop)
      data.frame(variant = v, outcome = c("dep", "anx", "cad")[k], nat_main = 100*median(n0), nat_variant = 100*median(n1),
                 med_abs_diff_pp = 100*median(abs(m1 - m0)), max_abs_diff_pp = 100*max(abs(m1 - m0)), spearman = cor(m0, m1, method = "spearman"),
                 n_high_main = sum(E0[[k]] > 0.8), n_high_variant = sum(E1[[k]] > 0.8), class_agree = sum(cls(E0[[k]]) == cls(E1[[k]])),
                 high_to_low = sum(cls(E0[[k]]) == "H" & cls(E1[[k]]) == "L") + sum(cls(E0[[k]]) == "L" & cls(E1[[k]]) == "H"))
    }))
    sf <- shfrac(dr); r$shared_frac <- c(sprintf("%.2f (%.2f-%.2f)", sf[1,1], sf[2,1], sf[3,1]), sprintf("%.2f (%.2f-%.2f)", sf[1,2], sf[2,2], sf[3,2]), NA)
    r$max_rhat <- f$diag$max_rhat; r$divergences <- f$diag$divergences
    if (v == "specbym2") { rk <- summarise_draws(subset_draws(dr, variable = c(grep("^rho_k", variables(dr), value = TRUE), "sig_k[1]", "sig_k[2]")), "median", ~quantile(.x, c(.025, .975))); print(rk) }
    r
  }
  R <- do.call(rbind, lapply(c("ppc", "weighted", "specbym2"), cmp)); print(R, digits = 3)
  write.csv(R, file.path(TAB, "S12_review_sensitivity.csv"), row.names = FALSE)
  cat("main-fit shared fraction (recomputed):\n"); print(round(shfrac(M0), 2))
  # (d) posterior predictive check
  dr <- readRDS(file.path(MOD, "fit_review_ppc.rds"))$draws
  obs <- colSums(SD$cluster$y)
  yt <- as.matrix(as_draws_matrix(subset_draws(dr, variable = paste0("yrep_tot[", 1:4, "]"))))
  ppc_tot <- data.frame(cell = c("both", "dep_only", "anx_only", "neither"), observed = obs, rep_median = apply(yt, 2, median),
                        rep_lo = apply(yt, 2, quantile, .025), rep_hi = apply(yt, 2, quantile, .975), ppp = colMeans(yt >= matrix(obs, nrow(yt), 4, byrow = TRUE)))
  print(ppc_tot)
  od <- matrix(0, N, 4); for (c in seq_len(SD$cluster$C)) od[SD$cluster$area[c], ] <- od[SD$cluster$area[c], ] + SD$cluster$y[c, ]
  inside <- matrix(NA, N, 4)
  for (j in 1:4) { yd <- as.matrix(as_draws_matrix(subset_draws(dr, variable = paste0("yrep_dist[", 1:N, ",", j, "]"))))
    lo <- apply(yd, 2, quantile, .025); hi <- apply(yd, 2, quantile, .975); inside[, j] <- od[, j] >= lo & od[, j] <= hi
    if (j == 1) { ppc_dist <- data.frame(area_id = 1:N, obs_both = od[, 1], rep_med = apply(yd, 2, median), rep_lo = lo, rep_hi = hi) } }
  cat("district x cell observed counts inside 95% predictive interval:", sum(inside), "of", length(inside), sprintf("(%.0f%%)", 100*mean(inside)), "; by cell:", colSums(inside), "\n")
  write.csv(ppc_tot, file.path(TAB, "S13_ppc_national.csv"), row.names = FALSE)
  write.csv(ppc_dist, file.path(TAB, "S13b_ppc_district_both.csv"), row.names = FALSE)
}
