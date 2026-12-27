# =============================================================================
# 04_direct_estimates.R  -  STEP 4: DESIGN-BASED DIRECT ESTIMATES BY DISTRICT
# Survey-weighted prevalence, SE (Taylor linearisation, PSU = cluster, strata = v022),
# CV, design effect, case counts, and the sampling covariance between depression and
# anxiety (needed for the multivariate Fay-Herriot benchmark model).
# =============================================================================
source("00_config.R")
d <- readRDS(file.path(CLN_DIR, "BDHS2022_MH_clean.rds")) |>
  mutate(dep = as.numeric(depression == "Yes"), anx = as.numeric(anxiety == "Yes"), cad01 = as.numeric(cad == "Yes"))
des <- svydesign(ids = ~cluster, strata = ~strata, weights = ~wt, data = d, nest = TRUE)

est <- svyby(~ dep + anx + cad01, ~district_code, des, svymean, covmat = TRUE, deff = "replace")   # SRS-with-replacement deff (DHS weights are normalised)
V <- vcov(est)
ids <- as.character(est$district_code)
cov_da <- sapply(ids, function(k) V[paste0(k, ":dep"), paste0(k, ":anx")])

counts <- d |> group_by(district_code, district, division) |>
  summarise(n_women = n(), n_clusters = n_distinct(cluster),
            dep_cases = sum(dep), anx_cases = sum(anx), cad_cases = sum(cad01))

direct <- counts |>
  left_join(tibble(district_code = est$district_code,
                   dep_p = est$dep, dep_se = est$se.dep, dep_deff = est$DEff.dep,
                   anx_p = est$anx, anx_se = est$se.anx, anx_deff = est$DEff.anx,
                   cad_p = est$cad01, cad_se = est$se.cad01, cad_deff = est$DEff.cad01,
                   cov_dep_anx = cov_da), by = "district_code") |>
  mutate(dep_cv = ifelse(dep_p > 0, 100 * dep_se / dep_p, NA),
         anx_cv = ifelse(anx_p > 0, 100 * anx_se / anx_p, NA),
         cad_cv = ifelse(cad_p > 0, 100 * cad_se / cad_p, NA),
         corr_dep_anx = cov_dep_anx / (dep_se * anx_se),
         zero_case_flag = dep_cases == 0 | anx_cases == 0,
         reliable_direct = !zero_case_flag & dep_cv < 30 & anx_cv < 30) |>
  ungroup()

# national and division checks
nat <- svymean(~ dep + anx + cad01, des)
div <- svyby(~ dep + anx + cad01, ~division, des, svymean)
print(round(100 * coef(nat), 2)); print(div |> mutate(across(where(is.numeric), ~ round(100 * .x, 2))))

saveRDS(direct, file.path(CLN_DIR, "district_direct_estimates.rds"))
write.csv(direct, file.path(CLN_DIR, "district_direct_estimates.csv"), row.names = FALSE, na = "")
cat("DIRECT: zero-case districts (dep or anx):", sum(direct$zero_case_flag),
    "| districts with CV<30% for both:", sum(direct$reliable_direct, na.rm = TRUE), "of 64\n")
