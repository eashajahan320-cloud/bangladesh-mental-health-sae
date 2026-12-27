# =============================================================================
# 02_make_clean.R  -  STEP 2: CLEAN DATASET
# Analytic sample = 19,987 women who completed the long questionnaire (mental-health module).
# Outcomes follow the INTERNATIONAL STANDARD cut-offs:
#   depression = PHQ-9 >= 10 (Kroenke, Spitzer & Williams 2001)
#   anxiety    = GAD-7 >= 10 (Spitzer, Kroenke, Williams & Lowe 2006)
#   cad        = both (co-occurring anxiety and depression)
# Output: data/clean/BDHS2022_MH_clean.rds (+ .dta, .csv). Categorical variables are R factors.
# =============================================================================
source("00_config.R")
raw <- readRDS(file.path(RAW_DIR, "BDHS2022_raw.rds"))
d <- raw |> filter(sqtype == 1) |> zap_labels()      # numeric DHS codes from here on
stopifnot(nrow(d) == 19987)   # women in the mental-health module (long questionnaire)

# helpers ---------------------------------------------------------------------
yn   <- function(x) factor(x, levels = 0:1, labels = c("No", "Yes"))
fct  <- function(x, lev, lab) factor(x, levels = lev, labels = lab)
miss <- function(x, codes) replace(x, x %in% codes, NA)
dec  <- function(x) case_when(x %in% 1:2 ~ 1, x %in% 3:6 ~ 0, TRUE ~ NA_real_)   # DHS Guide: alone or jointly with husband = 1
grp_occ <- function(x) fct(recode(as.numeric(x), `0`=0,`1`=1,`2`=1,`3`=2,`4`=3,`5`=3,`6`=4,`7`=4,`8`=5,`9`=5,`98`=NA_real_),
                          0:5, c("Not working","Professional/clerical","Sales/business","Agriculture","Services/domestic","Manual labour"))
dist_lab <- attr(raw$sdist, "labels"); div_lab <- attr(raw$v024, "labels")
tc <- function(s) gsub("'S ", "'s ", tools::toTitleCase(s))

gad_items <- paste0("mth", 1:7); phq_items <- paste0("mth", 8:16)
gad_names <- paste0("gad_", c("nervous","worry_control","worry_much","relax","restless","irritable","afraid"))
phq_names <- paste0("phq_", c("interest","down","sleep","tired","appetite","failure","concentration","psychomotor","selfharm_thoughts"))

# ---- PHQ-9 / GAD-7 scoring (standard practice, Kroenke et al. PHQ manual):
#      items answered 7 (refused) / 8 (don't know) are missing; 1-2 missing items -> prorated score
#      (mean of answered items x number of items, rounded); > 2 missing -> score missing.
#      DHS's own scores (mth22, mth24) count missing items as 0; kept as *_dhs for reference.
score <- function(df, items) {
  x <- as.matrix(df[, items]); x[x %in% c(7, 8)] <- NA
  k <- rowSums(is.na(x)); s <- rowSums(x, na.rm = TRUE)
  ifelse(k == 0, s, ifelse(k <= 2, round(s / (length(items) - k) * length(items)), NA))
}
d <- d |> mutate(phq9_std = score(d, phq_items), gad7_std = score(d, gad_items),
                 mh_complete = !is.na(phq9_std) & !is.na(gad7_std))
excluded <- d |> filter(!mh_complete)
cat("Excluded (more than 2 PHQ-9 or GAD-7 items refused/don't know):", nrow(excluded), "women\n")
d <- d |> filter(mh_complete)

clean <- d |> transmute(
  # ---- identifiers & design
  caseid = trimws(caseid), cluster = v001, hh_no = v002, line_no = v003,
  strata = v022, wt = v005 / 1e6,
  division = fct(v024, as.numeric(div_lab), tc(names(div_lab))),
  district_code = sdist,
  district = fct(sdist, as.numeric(dist_lab), tc(names(dist_lab))),
  residence = fct(v025, c(2, 1), c("Rural", "Urban")),
  lat = LATNUM, lon = LONGNUM,

  # ---- outcomes (international standard cut-offs)
  gad7_score = gad7_std, phq9_score = phq9_std,
  depression = yn(as.integer(phq9_std >= PHQ9_CUT)),
  anxiety    = yn(as.integer(gad7_std >= GAD7_CUT)),
  cad        = yn(as.integer(phq9_std >= PHQ9_CUT & gad7_std >= GAD7_CUT)),
  any_cmd    = yn(as.integer(phq9_std >= PHQ9_CUT | gad7_std >= GAD7_CUT)),
  gad7_severity = cut(gad7_std, c(-1, 4, 9, 14, 21), labels = c("Minimal","Mild","Moderate","Severe")),
  phq9_severity = cut(phq9_std, c(-1, 4, 9, 14, 19, 27), labels = c("Minimal","Mild","Moderate","Moderately severe","Severe")),
  gad7_score_dhs = mth24, phq9_score_dhs = mth22,
  mh_item_nonresponse = rowSums(across(all_of(c(gad_items, phq_items)), ~ .x %in% c(7, 8))),
  mh_sought_help = yn(mth17), mh_told_depression = yn(mth19), mh_told_anxiety = yn(mth20),
  mh_medication_2wk = yn(mth21),

  # ---- individual
  age = v012,
  age5 = fct(v013, 1:7, c("15-19","20-24","25-29","30-34","35-39","40-44","45-49")),
  age3 = cut(v012, c(14, 24, 34, 49), labels = c("15-24","25-34","35-49")),
  educ = fct(v106, 0:3, c("No education","Primary","Secondary","Higher")),
  educ_years = miss(v133, 97:99),
  educ3 = cut(miss(v133, 97:99), c(-1, 5, 9, 99),
              labels = c("None/primary (0-5)","Secondary incomplete (6-9)","Secondary complete+ (10+)")),
  religion = fct(as.integer(v130 != 1), 0:1, c("Muslim","Non-Muslim")),
  working = yn(v714), occupation = grp_occ(v717),
  tv_freq = fct(v159, 0:2, c("Not at all","Less than once a week","At least once a week")),
  media_weekly = yn(as.integer(v157 >= 2 | v158 >= 2 | v159 >= 2)),
  internet_ever = yn(as.integer(v171a > 0)),
  mobile_own = yn(v169a), smartphone = yn(ifelse(v169a == 1, v169c, 0)),
  bank_account = yn(v170), mobile_money = yn(v169b),
  migrant = yn(case_when(v104 == 95 ~ 0, v104 < 95 ~ 1, TRUE ~ NA_real_)),

  # ---- reproductive
  ceb = v201, living_children = v218,
  living_children3 = cut(v218, c(-1, 0, 2, 99), labels = c("None","1-2","3+")),
  pregnant = fct(v213, 0:1, c("No/unsure","Yes")),
  pregnancy_trimester = cut(ifelse(v213 == 1, v214, NA), c(0, 3, 6, 10), labels = c("First","Second","Third")),
  postpartum = yn(as.integer(!is.na(v222) & v222 <= 12)),   # birth in last 12 months
  menopause = yn(as.integer(v226 == 994)),
  terminated_preg = yn(v228),
  child_death = yn(as.integer(v206 + v207 > 0)),
  age_first_birth = v212, teen_birth = yn(ifelse(is.na(v212), NA, as.integer(v212 < 18))),
  age_first_marriage = v511,
  child_marriage = yn(as.integer(v511 < 18)),
  age_first_sex = miss(replace(v531, v531 == 0, NA), 97:99),
  fp_current = fct(recode(v313, `0`=0,`1`=1,`2`=1,`3`=2), 0:2, c("None","Traditional","Modern")),
  last_birth_unintended = yn(recode(v367, `1`=0,`2`=1,`3`=1)),
  son_preference = yn(ifelse(v627 < 90 & v628 < 90, as.integer(v627 > v628), NA)),
  pressured_pregnancy = yn(v636),
  # DHS Guide: BMI excludes pregnant women, births < 2 months before survey, flagged/implausible values
  bmi = ifelse(v445 >= 9998 | v213 == 1 | (!is.na(v222) & v222 < 2) | v445 < 1200 | v445 > 6000, NA, v445 / 100),
  bmi3 = cut(bmi, c(0, 18.5, 25, 99), right = FALSE, labels = c("Underweight","Normal","Overweight/obese")),

  # ---- marital
  marital_status = fct(recode(v501, `1`=0,`3`=1,`4`=2,`5`=2), 0:2, c("Currently married","Widowed","Divorced/separated")),
  husband_residence = fct(ifelse(v501 == 1, v504, NA), 1:3, c("Living with her","Elsewhere in Bangladesh","Abroad")),
  husband_educ = fct(miss(v701, 8), 0:3, c("No education","Primary","Secondary","Higher")),
  husband_educ3 = cut(miss(v715, 97:99), c(-1, 5, 9, 99),
                      labels = c("None/primary","Secondary incomplete","Secondary complete+")),
  husband_occupation = grp_occ(v705),
  husband_age = miss(v730, 97:99), age_gap = miss(v730, 97:99) - v012,
  sex_last_week = yn(ifelse(v501 == 1, as.integer(v527 %in% c(100:107, 201)), NA)),
  sexually_inactive = yn(as.integer(v536 != 1)),

  # ---- empowerment, gender norms, access to care
  dec_health = yn(dec(v743a)), dec_purchase = yn(dec(v743b)),
  dec_visits = yn(dec(v743d)), dec_husband_money = yn(dec(v743f)),
  autonomy_all3 = yn(ifelse(is.na(v743a), NA, as.integer(dec(v743a) + dec(v743b) + dec(v743d) == 3))),
  wifebeat_justify_n = (v744a == 1) + (v744b == 1) + (v744c == 1) + (v744d == 1) + (v744e == 1),
  wifebeat_justify_any = yn(as.integer(wifebeat_justify_n > 0)),
  owns_house = yn(as.integer(v745a > 0)), owns_land = yn(as.integer(v745b > 0)),
  study_after_marriage = yn(ifelse(s716c == 1, as.integer(s716d > 0), NA)),
  work_after_marriage  = yn(ifelse(s716e == 1, as.integer(s716f > 0), NA)),
  barrier_permission = yn(as.integer(v467b == 1)), barrier_money = yn(as.integer(v467c == 1)),
  barrier_distance = yn(as.integer(v467d == 1)), barrier_alone = yn(as.integer(v467f == 1)),
  barrier_any = yn(as.integer(v467b == 1 | v467c == 1 | v467d == 1 | v467f == 1)),

  # ---- household
  relation_head = factor(case_when(v150 == 2 ~ "Wife", v150 == 3 ~ "Daughter", v150 == 4 ~ "Daughter-in-law",
                                   v150 == 1 ~ "Self (head)", TRUE ~ "Other"),
                         levels = c("Wife","Daughter","Daughter-in-law","Self (head)","Other")),
  female_head = yn(as.integer(v151 == 2)),
  hh_size = v136, hh_size2 = fct(as.integer(v136 >= 5), 0:1, c("1-4","5+")),
  wealth = fct(v190, 1:5, c("Poorest","Poorer","Middle","Richer","Richest")),
  wealth3 = fct(recode(v190, `1`=0,`2`=0,`3`=1,`4`=2,`5`=2), 0:2, c("Poor","Middle","Rich")),
  wealth_score = v191 / 1e5,
  persons_per_room = round(hv009 / ifelse(hv216 > 0, hv216, NA), 2)
)

# item-level PHQ-9 / GAD-7 (7 = refused, 8 = don't know -> NA)
items <- d[, c(gad_items, phq_items)] |> mutate(across(everything(), ~ miss(.x, c(7, 8))))
names(items) <- c(gad_names, phq_names)
clean <- bind_cols(clean[, 1:which(names(clean) == "phq9_score")], items,
                   clean[, (which(names(clean) == "phq9_score") + 1):ncol(clean)])

# variable labels -------------------------------------------------------------
var_label(clean) <- list(
  wt = "Women's sample weight (v005/1e6)", strata = "Sampling stratum (v022)", cluster = "PSU (v001)",
  district = "District (sdist)", district_code = "District BBS geocode (sdist)",
  gad7_score = "GAD-7 total score 0-21 (standard scoring)", phq9_score = "PHQ-9 total score 0-27 (standard scoring)",
  gad7_score_dhs = "GAD-7 score as computed by DHS (mth24)", phq9_score_dhs = "PHQ-9 score as computed by DHS (mth22)",
  depression = "Depression: PHQ-9 >= 10", anxiety = "Anxiety: GAD-7 >= 10",
  cad = "Co-occurring anxiety and depression (both >= 10)", any_cmd = "Either depression or anxiety",
  mh_item_nonresponse = "No. of PHQ-9/GAD-7 items refused or don't know (0-2; prorated)",
  sex_last_week = "Sex within last 7 days (currently married)", wifebeat_justify_n = "No. of 5 reasons justifying wife-beating",
  autonomy_all3 = "Takes part in all 3 decisions: health, large purchases, visits (currently married)",
  persons_per_room = "Household members per sleeping room (HR)")

saveRDS(clean, file.path(CLN_DIR, "BDHS2022_MH_clean.rds"))
write_dta(clean |> mutate(across(where(is.factor), ~ labelled::to_labelled(.x))), file.path(CLN_DIR, "BDHS2022_MH_clean.dta"))
write.csv(clean, file.path(CLN_DIR, "BDHS2022_MH_clean.csv"), row.names = FALSE, na = "")

# validation against published figures -----------------------------------------
des <- svydesign(ids = ~cluster, strata = ~strata, weights = ~wt, data = clean, nest = TRUE)
des <- update(des, dep = as.numeric(depression == "Yes"), anx = as.numeric(anxiety == "Yes"),
              cad01 = as.numeric(cad == "Yes"), gad6 = as.numeric(gad7_score >= 6))
chk <- svymean(~ dep + anx + cad01 + gad6, des)
print(round(100 * cbind(pct = coef(chk), se = SE(chk)), 2))
# expected: depression 4.92, anxiety 4.37, CAD 2.43; GAD>=6 = 19.48 (matches Amin 2025 / BDHS report)
cat("CLEAN:", nrow(clean), "women x", ncol(clean), "variables saved to", CLN_DIR, "\n")
