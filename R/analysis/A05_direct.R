# A05 - design-based direct estimates (districts and divisions) for the main sample,
# with the 3x3 sampling covariance of (dep, anx, cad) and logit-scale variances
source("A00_setup.R")
d <- load_sample("main"); des <- des_of(d)
map <- readRDS(file.path(CLN, "district_map.rds"))
key <- sf::st_drop_geometry(map)[, c("area_id", "district_code", "district_bbs", "division_bbs", AUX,
                                     "emw15_49_est", "urban_pct", "pop_female")]

direct_by <- function(by, outs = c("dep", "anx", "cadi")) {
  f <- as.formula(paste0("~", paste(outs, collapse = "+")))
  s <- svyby(f, as.formula(paste0("~", by)), des, svymean, covmat = TRUE, deff = "replace")
  V <- vcov(s); g <- as.character(s[[by]]); k <- length(outs)
  out <- data.frame(g = g)
  for (j in seq_along(outs)) out[[paste0(outs[j], "_p")]] <- s[[outs[j]]]
  vlist <- vector("list", length(g))
  for (i in seq_along(g)) {
    idx <- paste0(g[i], ":", outs); Vi <- V[idx, idx]; vlist[[i]] <- Vi
    for (j in seq_along(outs)) out[[paste0(outs[j], "_var")]][i] <- Vi[j, j]
    out$cov_dep_anx[i] <- Vi[1, 2]
  }
  for (j in seq_along(outs)) out[[paste0(outs[j], "_deff")]] <- s[[paste0("DEff.", outs[j])]]
  list(est = out, V = setNames(vlist, g))
}

dd <- direct_by("district_code")
cnt <- d |> group_by(district_code) |>
  summarise(n = n(), n_clusters = n_distinct(cluster), dep_cases = sum(dep), anx_cases = sum(anx), cadi_cases = sum(cadi),
            n_urban_cl = n_distinct(cluster[residence == "Urban"]), n_rural_cl = n_distinct(cluster[residence == "Rural"]))
D <- dd$est |> mutate(district_code = as.numeric(g)) |> select(-g) |> left_join(cnt, by = "district_code") |>
  right_join(key, by = "district_code") |> arrange(area_id)
for (y in c("dep", "anx", "cadi")) {
  p <- D[[paste0(y, "_p")]]; v <- D[[paste0(y, "_var")]]
  D[[paste0(y, "_se")]]   <- sqrt(v)
  D[[paste0(y, "_cv")]]   <- ifelse(p > 0, 100 * sqrt(v) / p, NA)
  D[[paste0(y, "_logit")]] <- ifelse(p > 0 & p < 1, qlogis(p), NA)
  D[[paste0(y, "_vlogit")]] <- ifelse(p > 0 & p < 1 & v > 0, v / (p * (1 - p))^2, NA)
  D[[paste0(y, "_lo")]] <- pmax(0, p - qnorm(.975) * sqrt(v)); D[[paste0(y, "_hi")]] <- p + qnorm(.975) * sqrt(v)
}
D$corr_dep_anx <- with(D, cov_dep_anx / sqrt(dep_var * anx_var))
D$neff_dep <- with(D, ifelse(dep_var > 0, dep_p * (1 - dep_p) / dep_var, NA))
Vd <- dd$V[as.character(D$district_code)]
saveRDS(list(D = D, V = Vd), file.path(MOD, "direct_district.rds"))
write.csv(D, file.path(TAB, "S3_direct_district.csv"), row.names = FALSE)

dv <- direct_by("division"); DV <- dv$est; names(DV)[1] <- "division"
for (y in c("dep", "anx", "cadi")) DV[[paste0(y, "_se")]] <- sqrt(DV[[paste0(y, "_var")]])
saveRDS(DV, file.path(MOD, "direct_division.rds")); write.csv(DV, file.path(TAB, "S4_direct_division.csv"), row.names = FALSE)

sm <- function(x) round(c(min = min(x, na.rm = T), med = median(x, na.rm = T), max = max(x, na.rm = T)), 2)
cat("n women per district:", sm(D$n), " clusters:", sm(D$n_clusters), "\n")
for (y in c("dep", "anx", "cadi")) cat(y, ": zero-case districts =", sum(D[[paste0(y, "_cases")]] == 0),
  "| CV median =", round(median(D[[paste0(y, "_cv")]], na.rm = T), 1),
  "| CV>30% or undefined =", sum(is.na(D[[paste0(y, "_cv")]]) | D[[paste0(y, "_cv")]] > 30), "\n")
cat("districts with <= 3 clusters:", sum(D$n_clusters <= 3), "\n")
print(DV[, c("division", "dep_p", "dep_se", "anx_p", "anx_se", "cadi_p")], digits = 3)
