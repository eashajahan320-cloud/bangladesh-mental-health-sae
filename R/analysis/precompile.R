# compile the two Stan programs once, before parallel replicates start
suppressPackageStartupMessages(library(rstan)); rstan_options(auto_write = TRUE)
invisible(stan_model("stan/area_uni.stan", isystem = "stan")); invisible(stan_model("stan/cluster_biv.stan", isystem = "stan"))
cat("STAN COMPILED\n")
