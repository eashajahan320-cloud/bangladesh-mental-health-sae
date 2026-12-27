# =============================================================================
# 03_district_auxiliary.R  -  STEP 3: DISTRICT (AREA-LEVEL) AUXILIARY DATA
#  a) Corrects the BBS PHC 2022 admin-02 table (row misalignment in sheets 1-3)
#  b) Builds 64-district auxiliary covariates for SAE
#  c) Adds poverty rates (Poverty Map of Bangladesh 2022) from inputs_to_add/poverty_map_2022_district.csv
#  d) Estimates the number of ever-married women 15-49 per district (for burden counts
#     and population-weighted aggregation): census ever-married females 10+ x BDHS share aged 15-49
# =============================================================================
source("00_config.R")

b <- read_excel(BBS_FILE, sheet = 1)
stopifnot(nrow(b) == 64, ncol(b) == 445)
orig <- b
col <- function(i) b[[i + 1]]          # 0-based column index, as documented in the codebook

# ---- a) correction ----------------------------------------------------------
# Sheets 'Type of Dwelling_HH & Pop', 'Type of Household ', 'Type of Dwelling, Sex & Dist'
# (columns 4-36) carry values under the wrong district for 6 districts.
take_from <- c("Cox's Bazar" = "Cumilla", "Cumilla" = "Cox's Bazar",
               "Joypurhat" = "Chapainababganj", "Naogaon" = "Joypurhat",
               "Natore" = "Naogaon", "Chapainababganj" = "Natore")
blk <- (4:36) + 1
for (tgt in names(take_from)) {
  b[b$District == tgt, blk] <- orig[orig$District == take_from[[tgt]], blk]
}
stopifnot(all(col(5) == col(37)),                         # Population_Total == 'Population by Sex, Dist & Loca'
          all(col(4) == col(311)),                        # Household_Total == 'Household by Type of Dwelling'
          all(abs(rowSums(b[, c(88, 91, 94, 97, 100) + 1]) - col(5)) / col(5) < 0.001))  # religion totals
# Narayanganj roof % stored as text "s"
nar <- b$District == "Narayanganj"
b[[362]] <- suppressWarnings(as.numeric(b[[362]]))
b[[362]][nar] <- round(col(355)[nar] / col(352)[nar] * 100, 2)
names(b)[302:309] <- c("#Pop_HomeDistrict", "%Pop_HomeDistrict", "#Male_HomeDistrict", "%Male_HomeDistrict",
                       "#Female_HomeDistrict", "%Female_HomeDistrict", "#Hijra_HomeDistrict", "%Hijra_HomeDistrict")
write.csv(b, file.path(CLN_DIR, "BBS_PHC2022_district_full_corrected.csv"), row.names = FALSE)

# ---- b) auxiliary covariates ------------------------------------------------
pct <- function(num, den, k = 2) round(100 * num / den, k)
aux <- tibble(
  district_code = as.integer(b$District_Geocode), district_bbs = b$District,
  division_bbs = b$Division, division_code_bbs = as.integer(b$Division_Geocode),
  adm2_pcode = sprintf("BD%02d%02d", as.integer(b$Division_Geocode), as.integer(b$District_Geocode)),
  pop_total = col(5), pop_female = col(23), households = col(4),
  pop_density_km2 = col(12), urban_pct = pct(col(45), col(37)),
  slum_pop_pct = pct(col(9), col(5), 3), avg_hh_size = col(444),
  literacy7_total = col(137), literacy7_female = col(139),
  literacy7_female_rural = col(142), literacy7_female_urban = col(145),
  neet15_24_total = col(215), neet15_24_female = col(217),
  female_employed_pct_5plus = pct(col(178), col(175)), female_hhwork_pct_5plus = pct(col(181), col(175)),
  female_mobile_15plus = col(253), female_internet_15plus = col(271),
  female_fin_account = col(280), female_mobile_bank = col(289),
  female_married_pct_10plus = pct(col(78), col(72)), female_widowed_pct_10plus = pct(col(81), col(72)),
  female_div_sep_pct_10plus = pct(col(84) + col(87), col(72), 3),
  muslim_pct = pct(col(88), col(5)), hindu_pct = pct(col(91), col(5)), ethnic_pct = pct(col(296), col(5), 3),
  sex_ratio = col(104), dependency_ratio = col(105), child_woman_ratio = col(106), pop_growth_rate = col(103),
  mental_illness_disability_per_1000 = round(1000 * col(118) / col(5), 4),
  returned_migrant_pct = col(310), remittance_hh_pct = pct(col(429), col(4)),
  home_district_ratio = round(col(301) / col(5), 3),
  kancha_jhupri_pct = round(col(384) + col(385), 2), soil_floor_pct = col(374),
  grid_electricity_pct = col(415), clean_fuel_pct = round(col(424) + col(425) + col(426) + col(427), 2),
  ever_married_females_10plus = col(78) + col(81) + col(84) + col(87),
  ever_married_females_10plus_urban_share = NA_real_
)

# ---- c) poverty map 2022 ----------------------------------------------------
# Source: BBS, World Bank & WFP (2024). Poverty Map of Bangladesh 2022: Small Area Estimation,
# District and Upazila Results. Annex 1 (upper poverty line headcount %, SE, 2010 re-estimate) and
# Annex 2 (extreme poverty level; numeric district LPL rates are not published in the report).
pov_file <- file.path(ADD_DIR, "poverty_map_2022_district.csv")
pov <- read.csv(pov_file)
stopifnot(nrow(pov) == 64, setequal(pov$district_code, aux$district_code), !anyNA(pov$poverty_upl_2022))
# cross-check: the report's household population must equal the corrected census general-household population
stopifnot(all(pov$hh_population_2022[match(aux$district_code, pov$district_code)] == col(16)))
aux <- aux |> left_join(pov |> select(-district, -hh_population_2022), by = "district_code") |>
  mutate(extreme_poverty_lpl_2022_level = factor(extreme_poverty_lpl_2022_level, levels = c("Low", "Moderate", "High")))

# ---- d) ever-married women 15-49 per district --------------------------------
pr <- read_dta(file.path(DHS_DIR, "BDPR81DT", "BDPR81FL.DTA"),
               col_select = c(hv005, hv025, hv104, hv105, hv115, shdist)) |> zap_labels()
share <- pr |>
  filter(hv104 == 2, hv105 >= 10, hv105 < 98, hv115 %in% c(1, 3, 4)) |>      # ever-married females 10+
  group_by(district_code = shdist) |>
  summarise(share_15_49 = sum(hv005 * (hv105 >= 15 & hv105 <= 49)) / sum(hv005),
            urban_share_emw = sum(hv005 * (hv105 >= 15 & hv105 <= 49) * (hv025 == 1)) /
                              sum(hv005 * (hv105 >= 15 & hv105 <= 49)))
aux <- aux |> left_join(share, by = "district_code") |>
  mutate(emw15_49_est = round(ever_married_females_10plus * share_15_49),
         emw15_49_urban_est = round(emw15_49_est * urban_share_emw),
         emw15_49_rural_est = emw15_49_est - emw15_49_urban_est) |>
  select(-ever_married_females_10plus_urban_share)
attr(aux$emw15_49_est, "note") <- "Census ever-married females 10+ x BDHS-PR weighted share aged 15-49 (district)"

saveRDS(aux, file.path(CLN_DIR, "district_auxiliary.rds"))
write.csv(aux, file.path(CLN_DIR, "district_auxiliary.csv"), row.names = FALSE, na = "")
cat("AUX:", nrow(aux), "districts x", ncol(aux), "columns. Ever-married women 15-49 (national est.):",
    format(sum(aux$emw15_49_est), big.mark = ","), "\n")
