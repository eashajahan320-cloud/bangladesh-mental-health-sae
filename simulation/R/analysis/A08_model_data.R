# A08 - model-ready data for Stan (area level and cluster level)
source("A00_setup.R")
G   <- readRDS(file.path(MOD, "graph_stan.rds"))
dir <- readRDS(file.path(MOD, "direct_district.rds")); D <- dir$D

make_X <- function(D) { X <- scale(as.matrix(D[, AUX])); attr(X, "scaled:center") <- NULL; attr(X, "scaled:scale") <- NULL; X }
gh <- function(n) {                     # Gauss-Hermite for E[f(Z)], Z ~ N(0,1) (Golub-Welsch)
  i <- seq_len(n - 1); J <- matrix(0, n, n); J[cbind(i, i + 1)] <- sqrt(i / 2); J[cbind(i + 1, i)] <- sqrt(i / 2)
  e <- eigen(J, symmetric = TRUE); list(x = sqrt(2) * e$values, w = e$vectors[1, ]^2)
}

build_area <- function(D, des_full, y = c("dep", "anx", "cadi")) {
  X <- make_X(D)
  base <- list(N = nrow(D), K = ncol(X), X = X, dfree = pmax(D$n_clusters - 1, 1), n = D$n,
               N_edges = G$N_edges, node1 = G$node1, node2 = G$node2, scale = G$scale, gam = G$gam,
               lam_phi = G$lam_phi, lam_sigma = G$lam_sigma, in_fit = rep(1L, nrow(D)))
  uni <- lapply(setNames(y, y), function(v) c(base, list(phat = D[[paste0(v, "_p")]], vhat = D[[paste0(v, "_var")]],
                                                          has_v = as.integer(D[[paste0(v, "_var")]] > 0))))
  V <- vcov(svymean(~dep + anx, des_full)); rs <- V[1, 2] / sqrt(V[1, 1] * V[2, 2])
  biv <- c(base, list(phat = lapply(seq_len(nrow(D)), function(i) c(D$dep_p[i], D$anx_p[i])),
                      vhat = cbind(D$dep_var, D$anx_var), has_v = cbind(as.integer(D$dep_var > 0), as.integer(D$anx_var > 0)),
                      rs = rs))
  list(uni = uni, biv = biv, rs = rs)
}

build_cluster <- function(d, D, yv = c("dep", "anx")) {
  X <- make_X(D)
  cl <- d |> mutate(y1 = .data[[yv[1]]], y2 = .data[[yv[2]]]) |>
    group_by(cluster, district_code, residence) |>
    summarise(y11 = sum(y1 == 1 & y2 == 1), y10 = sum(y1 == 1 & y2 == 0), y01 = sum(y1 == 0 & y2 == 1),
              y00 = sum(y1 == 0 & y2 == 0), .groups = "drop") |>
    left_join(D[, c("district_code", "area_id")], by = "district_code") |> arrange(cluster)
  g <- gh(7)
  list(C = nrow(cl), N = nrow(D), K = ncol(X), X = X, area = cl$area_id, urban = as.numeric(cl$residence == "Urban"),
       y = as.matrix(cl[, c("y11", "y10", "y01", "y00")]), shared_model = 1L,
       N_edges = G$N_edges, node1 = G$node1, node2 = G$node2, scale = G$scale, gam = G$gam,
       lam_phi = G$lam_phi, lam_sigma = G$lam_sigma, qurb = D$urban_pct / 100,   # census 2022 urban share (survey-based share is 0 where no urban cluster was sampled)
       NG = length(g$x), gh_x = g$x, gh_w = g$w, in_fit = rep(1L, nrow(cl)), cluster_id = cl$cluster)
}

if (sys.nframe() == 0) {
  d <- load_sample("main"); des <- des_of(d)
  A <- build_area(D, des); Cd <- build_cluster(d, D)
  saveRDS(list(area = A, cluster = Cd), file.path(MOD, "stan_data_main.rds"))
  cat("sampling correlation dep-anx (national):", round(A$rs, 3), "\n")
  cat("clusters:", Cd$C, " women:", sum(Cd$y), " urban share range:", round(range(Cd$qurb), 3), "\n")
  cat("district covariate correlations:\n"); print(round(cor(D[, AUX]), 2))
  cat("max VIF:", round(max(diag(solve(cor(D[, AUX])))), 2), "\n")
  cat("GH check E[Z^2] =", round(sum(gh(7)$w * gh(7)$x^2), 6), "\n")
}
