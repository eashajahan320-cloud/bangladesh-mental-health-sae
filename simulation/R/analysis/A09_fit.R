# A09 - fit the SAE models in Stan; usage: Rscript A09_fit.R <model> [dataset]
# models: M1_dep M1_anx M1_cadi M2_dep M2_anx M2_cadi M3 M4 M5 M5sep
source("A00_setup.R"); suppressPackageStartupMessages({ library(rstan); library(posterior) })
args <- commandArgs(TRUE); mname <- args[1]; dset <- ifelse(length(args) > 1, args[2], "main")
SD <- readRDS(file.path(MOD, paste0("stan_data_", dset, ".rds")))
iter <- as.integer(Sys.getenv("ITER", "2000")); chains <- 4
fit_stan <- function(file, data, pars_out, adapt = 0.95, td = 12) {
  rstan_options(auto_write = TRUE); sm <- stan_model(file.path("stan", file), isystem = "stan")
  sampling(sm, data = data, chains = chains, iter = iter, warmup = iter / 2, cores = 2, seed = 20261023,
           control = list(adapt_delta = adapt, max_treedepth = td), refresh = 0, pars = pars_out)
}
t0 <- Sys.time()
if (startsWith(mname, "M1") || startsWith(mname, "M2")) {
  y <- sub("^M[12]_", "", mname); dat <- SD$area$uni[[y]]; dat$spatial <- as.integer(startsWith(mname, "M2"))
  fit <- fit_stan("area_uni.stan", dat, c("alpha", "b", "sigma", "rho", "g0", "g1", "g2", "tau", "p", "log_lik"))
  key <- c("alpha", "b", "sigma", if (dat$spatial) "rho", "g1", "g2", "tau")
} else if (mname %in% c("M3", "M4")) {
  dat <- SD$area$biv; dat$mode <- ifelse(mname == "M3", 3L, 4L)
  outp <- c("alpha", "b", "sig", "g0", "g1", "g2", "tau", "p", "log_lik", if (mname == "M3") "cor_re" else c("sig_s", "rho", "logdelta", "shared"))
  fit <- fit_stan("area_biv.stan", dat, outp)
  key <- c("alpha", "b", "sig", if (mname == "M3") "cor_re" else c("sig_s", "rho", "logdelta"), "tau")
} else {
  dat <- SD$cluster; dat$shared_model <- as.integer(mname == "M5"); dat$cluster_id <- NULL
  outp <- c("a", "bu", "b", "lor", "tau_c", "cor_cluster", if (mname == "M5") c("sig_s", "rho_s", "delta", "sig_k", "phi", "area_eff")
            else c("sig_k", "rho_k", "area_eff"), "prev", "log_lik")
  fit <- fit_stan("cluster_biv.stan", dat, outp, adapt = 0.95, td = 12)
  key <- c("a", "bu", if (dat$K > 0) "b", "lor", "tau_c", "cor_cluster", if (mname == "M5") c("sig_s", "rho_s", "delta", "sig_k") else c("sig_k", "rho_k"))
}
mins <- round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)
dr <- as_draws_df(fit)
summ <- summarise_draws(subset_draws(dr, variable = key), "mean", "sd", ~quantile(.x, c(.025, .5, .975)), "rhat", "ess_bulk", "ess_tail")
allv <- summarise_draws(subset_draws(dr, variable = setdiff(variables(dr), grep("log_lik", variables(dr), value = TRUE))),
                        "rhat", "ess_bulk", "ess_tail")
sp <- get_sampler_params(fit, inc_warmup = FALSE)
diagn <- data.frame(model = mname, dataset = dset, minutes = mins, iter = iter, chains = chains,
                    max_rhat = max(allv$rhat, na.rm = TRUE), min_ess_bulk = min(allv$ess_bulk, na.rm = TRUE),
                    min_ess_tail = min(allv$ess_tail, na.rm = TRUE),
                    divergences = sum(sapply(sp, function(x) sum(x[, "divergent__"]))),
                    max_treedepth_hits = sum(sapply(sp, function(x) sum(x[, "treedepth__"] >= 12))))
print(diagn); print(summ, n = 50)
saveRDS(list(draws = dr, summary = summ, diag = diagn), file.path(MOD, paste0("fit_", mname, "_", dset, ".rds")))
