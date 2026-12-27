# =============================================================================
# 06_codebook.R  -  STEP 6: CODEBOOK (Excel) generated from the final data
# Output: Codebook_BDHS2022_MH.xlsx in the R_pipeline folder
# =============================================================================
source("00_config.R")
if (!requireNamespace("writexl", quietly = TRUE)) install.packages("writexl")
raw    <- readRDS(file.path(RAW_DIR, "BDHS2022_raw.rds"))
clean  <- readRDS(file.path(CLN_DIR, "BDHS2022_MH_clean.rds"))
aux    <- readRDS(file.path(CLN_DIR, "district_auxiliary.rds"))
direct <- readRDS(file.path(CLN_DIR, "district_direct_estimates.rds"))

# ---- variable dictionary: name | label | source DHS variable(s) and rule | reference ----
D <- function(...) { x <- matrix(c(...), ncol = 4, byrow = TRUE)
  data.frame(variable = x[, 1], label = x[, 2], source_rule = x[, 3], reference = x[, 4]) }
dict <- D(
 "caseid","Respondent ID","caseid","DHS",
 "cluster","Primary sampling unit (cluster)","v001","DHS design",
 "hh_no","Household number","v002","DHS",
 "line_no","Respondent line number","v003","DHS",
 "strata","Sampling stratum (division x urban/rural; 16 strata)","v022","DHS design",
 "wt","Women's sample weight","v005 / 1,000,000","Guide to DHS Statistics",
 "division","Administrative division","v024","DHS",
 "district_code","District BBS geocode (joins to census and map)","sdist","DHS / BBS",
 "district","District name","sdist label","DHS",
 "residence","Place of residence","v025","DHS",
 "lat","Cluster latitude (displaced up to 2 km urban / 5-10 km rural, within district)","BDGE81FL LATNUM","DHS GPS",
 "lon","Cluster longitude (displaced, within district)","BDGE81FL LONGNUM","DHS GPS",
 "gad7_score","GAD-7 total score 0-21","sum of mth1-mth7 (0-3 each); 7/8 = missing; 1-2 missing items prorated; >2 missing -> excluded","Spitzer et al. 2006",
 "phq9_score","PHQ-9 total score 0-27","sum of mth8-mth16 (0-3 each); 7/8 = missing; 1-2 missing items prorated; >2 missing -> excluded","Kroenke et al. 2001",
 "gad_nervous","GAD-7 item 1: nervous, anxious, on edge","mth1 (0 never,1 rarely,2 often,3 always)","GAD-7",
 "gad_worry_control","GAD-7 item 2: not able to stop/control worrying","mth2","GAD-7",
 "gad_worry_much","GAD-7 item 3: worrying too much","mth3","GAD-7",
 "gad_relax","GAD-7 item 4: trouble relaxing","mth4","GAD-7",
 "gad_restless","GAD-7 item 5: restless, hard to sit still","mth5","GAD-7",
 "gad_irritable","GAD-7 item 6: easily annoyed/irritable","mth6","GAD-7",
 "gad_afraid","GAD-7 item 7: afraid something awful might happen","mth7","GAD-7",
 "phq_interest","PHQ-9 item 1: little interest or pleasure","mth8","PHQ-9",
 "phq_down","PHQ-9 item 2: down, depressed, hopeless","mth9","PHQ-9",
 "phq_sleep","PHQ-9 item 3: sleep problems","mth10","PHQ-9",
 "phq_tired","PHQ-9 item 4: tired, little energy","mth11","PHQ-9",
 "phq_appetite","PHQ-9 item 5: poor appetite or overeating","mth12","PHQ-9",
 "phq_failure","PHQ-9 item 6: feeling bad about self/failure","mth13","PHQ-9",
 "phq_concentration","PHQ-9 item 7: trouble concentrating","mth14","PHQ-9",
 "phq_psychomotor","PHQ-9 item 8: moving/speaking slowly or restless","mth15","PHQ-9",
 "phq_selfharm_thoughts","PHQ-9 item 9: thoughts of being better off dead/self-harm","mth16","PHQ-9",
 "depression","Depression (moderate to severe): PHQ-9 >= 10","phq9_score >= 10","Kroenke et al. 2001 (sens 88%, spec 88%)",
 "anxiety","Anxiety (moderate to severe): GAD-7 >= 10","gad7_score >= 10","Spitzer et al. 2006 (sens 89%, spec 82%)",
 "cad","Co-occurring anxiety and depression","depression == Yes & anxiety == Yes","Synopsis; Hossain et al. 2026",
 "any_cmd","Depression or anxiety","depression == Yes | anxiety == Yes","",
 "gad7_severity","GAD-7 severity","0-4 minimal, 5-9 mild, 10-14 moderate, 15-21 severe","Spitzer et al. 2006",
 "phq9_severity","PHQ-9 severity","0-4, 5-9, 10-14, 15-19, 20-27","Kroenke et al. 2001",
 "gad7_score_dhs","GAD-7 score as distributed by DHS (missing items counted as 0)","mth24","Reference only",
 "phq9_score_dhs","PHQ-9 score as distributed by DHS (missing items counted as 0)","mth22","Reference only",
 "mh_item_nonresponse","No. of PHQ-9/GAD-7 items answered refused/don't know (0-2)","count of mth1-16 in {7,8}","",
 "mh_sought_help","Ever sought help for these symptoms","mth17 (asked if any symptom reported)","",
 "mh_told_depression","Ever told by a provider she has depression","mth19","",
 "mh_told_anxiety","Ever told by a provider she has anxiety","mth20","",
 "mh_medication_2wk","Took prescribed medication for depression/anxiety, last 2 weeks","mth21","",
 "age","Age (years)","v012","DHS",
 "age5","Age, 5-year groups","v013","DHS",
 "age3","Age, 3 groups","v012: 15-24 / 25-34 / 35-49","Amin 2025; Mimi 2026; Hossain 2026",
 "educ","Education level","v106","Guide to DHS Statistics",
 "educ_years","Years of schooling","v133","DHS",
 "educ3","Education (Amin et al. grouping)","v133: 0-5 / 6-9 / 10+","Amin 2025",
 "religion","Religion","v130: Islam vs other","Amin 2025; Sheoti 2024; Haque 2025",
 "working","Currently working","v714","Guide to DHS Statistics",
 "occupation","Occupation (grouped)","v717 regrouped","Hossain 2026",
 "tv_freq","Frequency of watching television","v159","Amin 2025",
 "media_weekly","Reads newspaper, listens to radio or watches TV at least once a week","v157/v158/v159 >= 2","Guide to DHS Statistics",
 "internet_ever","Ever used the internet","v171a > 0","Sheoti 2024; Tohan 2025",
 "mobile_own","Owns a mobile phone","v169a","Tohan 2025",
 "smartphone","Owns a smartphone (No if no phone)","v169c; 0 if v169a = 0","Tohan 2025",
 "bank_account","Has a bank/financial institution account","v170","Sheoti 2024",
 "mobile_money","Used mobile phone for financial transactions, last 12 months","v169b","",
 "migrant","Has not always lived in current place","v104: 95 always = No; <95 = Yes; visitor = NA","Mimi 2026",
 "ceb","Children ever born","v201","DHS",
 "living_children","Number of living children","v218","DHS",
 "living_children3","Living children, grouped","v218: 0 / 1-2 / 3+","Amin 2025",
 "pregnant","Currently pregnant","v213","Amin 2025",
 "pregnancy_trimester","Trimester (pregnant women)","v214 months: 1-3 / 4-6 / 7-10","Mahin 2025; Rahman 2025",
 "postpartum","Birth in the last 12 months","v222 <= 12","Amin 2025",
 "menopause","In menopause (self-reported)","v226 == 994","Amin 2025",
 "terminated_preg","Ever had a terminated pregnancy","v228","Haque 2025; Tohan 2025; Hossain 2026",
 "child_death","Ever experienced death of a child","v206 + v207 > 0","Haque 2025",
 "age_first_birth","Age at first birth","v212","DHS",
 "teen_birth","First birth before age 18","v212 < 18","Tohan 2025",
 "age_first_marriage","Age at first marriage/cohabitation","v511","Guide to DHS Statistics",
 "child_marriage","Married before age 18","v511 < 18","Haque 2025; SDG 5.3",
 "age_first_sex","Age at first sex","v531; 0 (never) = NA","Tohan 2025",
 "fp_current","Current contraceptive use","v313","Guide to DHS Statistics",
 "last_birth_unintended","Last birth (last 5 years) mistimed or unwanted","v367 2/3 = Yes","Thakuri 2026",
 "son_preference","Ideal number of sons > ideal number of daughters","v627 > v628 (numeric answers)","Thakuri 2026",
 "pressured_pregnancy","Husband/family pressured her to become pregnant","v636","Tohan 2025",
 "bmi","Body mass index (kg/m2), biomarker subsample","v445/100; excludes pregnant, birth <2 months, flagged, <12 or >60","Guide to DHS Statistics",
 "bmi3","BMI category","<18.5 / 18.5-24.9 / 25+","WHO; Hossain 2026",
 "marital_status","Current marital status","v501","Amin 2025",
 "husband_residence","Husband's residence (currently married)","v504","Amin 2025; Mimi 2026",
 "husband_educ","Husband's education level (currently married)","v701; 8 = NA","Sheoti 2024; Tohan 2025",
 "husband_educ3","Husband's education (Amin grouping)","v715: 0-5 / 6-9 / 10+","Amin 2025",
 "husband_occupation","Husband's occupation (grouped)","v705 regrouped","Hossain 2026",
 "husband_age","Husband's age","v730","Hossain 2026",
 "age_gap","Husband's age minus woman's age","v730 - v012","Haque 2025",
 "sex_last_week","Had sex in the last 7 days (currently married)","v527 in 100-107 or 201","Amin 2025",
 "sexually_inactive","No sex in the last 4 weeks","v536 != 1","Hossain 2026",
 "dec_health","Decides on own health care alone or jointly with husband","v743a in 1,2","Guide to DHS Statistics",
 "dec_purchase","Decides on large household purchases alone or jointly","v743b in 1,2","Guide to DHS Statistics",
 "dec_visits","Decides on visits to family/relatives alone or jointly","v743d in 1,2","Guide to DHS Statistics",
 "dec_husband_money","Decides on use of husband's earnings alone or jointly","v743f in 1,2","Sheoti 2024",
 "autonomy_all3","Participates in all three decisions (health, purchases, visits)","dec_health & dec_purchase & dec_visits","Guide to DHS Statistics; Amin 2025",
 "wifebeat_justify_n","Number of reasons (0-5) for which wife-beating is justified","count of v744a-e == 1 (don't know = not agree)","Guide to DHS Statistics",
 "wifebeat_justify_any","Agrees wife-beating is justified for at least one reason","wifebeat_justify_n > 0","Guide to DHS Statistics",
 "owns_house","Owns a house alone or jointly","v745a > 0","Guide to DHS Statistics",
 "owns_land","Owns land alone or jointly","v745b > 0","Guide to DHS Statistics",
 "study_after_marriage","Continued studying after marriage (if studying before)","s716d > 0 among s716c == 1","Tohan 2025",
 "work_after_marriage","Continued working after marriage (if working before)","s716f > 0 among s716e == 1","Tohan 2025",
 "barrier_permission","Big problem getting permission to seek care","v467b == 1","Guide to DHS Statistics",
 "barrier_money","Big problem getting money for treatment","v467c == 1","Guide to DHS Statistics",
 "barrier_distance","Big problem: distance to health facility","v467d == 1","Guide to DHS Statistics",
 "barrier_alone","Big problem: not wanting to go alone","v467f == 1","Guide to DHS Statistics",
 "barrier_any","At least one big problem in accessing health care","any of the four","Guide to DHS Statistics; Mimi 2026",
 "relation_head","Relationship to household head","v150","Amin 2025",
 "female_head","Female-headed household","v151 == 2","Amin 2025",
 "hh_size","Household size","v136","DHS",
 "hh_size2","Household size, grouped","v136: 1-4 / 5+","Amin 2025",
 "wealth","Wealth quintile","v190","Guide to DHS Statistics",
 "wealth3","Wealth, 3 groups","v190: 1-2 / 3 / 4-5","Amin 2025",
 "wealth_score","Wealth index factor score","v191 / 100,000","DHS",
 "persons_per_room","Household members per sleeping room","HR hv009 / hv216","Koly 2025 (crowding)"
)
stopifnot(setequal(dict$variable, names(clean)))
dict <- dict[match(names(clean), dict$variable), ]
vals <- vapply(clean, function(x) {
  if (is.factor(x)) paste(seq_along(levels(x)), levels(x), sep = "=", collapse = "; ")
  else if (is.numeric(x)) sprintf("%g to %g", min(x, na.rm = TRUE), max(x, na.rm = TRUE)) else "text"
}, character(1))
dict$values <- vals
dict$type <- vapply(clean, function(x) if (is.factor(x)) "factor" else class(x)[1], character(1))
dict$n_nonmissing <- colSums(!is.na(clean)); dict$n_missing <- colSums(is.na(clean))
dict$why_missing <- case_when(
  dict$variable %in% c("husband_residence","husband_educ","husband_educ3","husband_occupation","husband_age","age_gap",
                       "sex_last_week","dec_health","dec_purchase","dec_visits","dec_husband_money","autonomy_all3",
                       "pressured_pregnancy") ~ "Asked only of currently married women (widowed/divorced/separated = NA); a few don't know",
  dict$variable %in% c("bmi","bmi3") ~ "Measured only in biomarker sub-sample (about half); pregnant/recent births excluded",
  dict$variable %in% c("age_first_birth","teen_birth") ~ "Women with no birth",
  dict$variable == "pregnancy_trimester" ~ "Not pregnant",
  dict$variable == "last_birth_unintended" ~ "No birth in last 5 years",
  dict$variable == "mh_sought_help" ~ "Asked only if at least one symptom was reported",
  dict$variable %in% c("study_after_marriage","work_after_marriage") ~ "Only women studying/working before marriage",
  dict$n_missing > 0 ~ "Refused, don't know, visitor or inconsistent answer",
  TRUE ~ "")
dict <- dict[, c("variable","label","type","values","source_rule","reference","n_nonmissing","n_missing","why_missing")]

rawdict <- data.frame(variable = names(raw),
  dhs_label = vapply(raw, function(x) { l <- attr(x, "label"); if (is.null(l)) "" else l }, character(1)),
  n_nonmissing = colSums(!is.na(raw)))

auxdict <- data.frame(column = names(aux), definition = c(
 "BBS district geocode (= BDHS sdist)","District name (BBS spelling)","Division","BBS division geocode","HDX/OCHA admin-2 P-code",
 "Total population (enumerated, PHC 2022)","Female population","Households","Population per km2","Urban population %",
 "Slum population %","Average household size (general households)","Literacy rate 7+ (%)","Female literacy rate 7+ (%)",
 "Female literacy 7+, rural (%)","Female literacy 7+, urban (%)","NEET 15-24, total (%)","NEET 15-24, female (%)",
 "Employed females / females 5+ (%)","Females 5+ doing household work (%)","Females 15+ owning mobile phone (%)",
 "Females 15+ using internet (%)","Females with financial account (%)","Females with mobile banking account (%)",
 "Currently married, % of females 10+","Widowed, % of females 10+","Divorced/separated, % of females 10+",
 "Muslim %","Hindu %","Ethnic population %","Sex ratio (males per 100 females)","Dependency ratio","Child-woman ratio",
 "Average annual population growth rate (%)","Persons with mental illness leading to disability per 1,000",
 "Returned migrants (%)","Households receiving foreign remittance (%)","Population by home district / resident population (out-migration indicator)",
 "Kancha + jhupri housing (%)","Households with soil/mud floor (%)","Grid electricity (%)","Clean cooking fuel: electricity, supply gas, LPG, biogas (%)",
 "Ever-married females 10+ (census)",
 "Poverty headcount, upper poverty line, 2022 (%) [Poverty Map 2022, Annex 1]","Standard error of poverty_upl_2022 (%)",
 "Poverty headcount, upper poverty line, 2010 re-estimate (%)","Extreme poverty level 2022 (Low <2.15%, Moderate, High >5.53%) [Annex 2; numeric rates not published]",
 "BDHS-PR weighted share of ever-married females 10+ aged 15-49","BDHS-PR weighted urban share of ever-married women 15-49",
 "Estimated ever-married women 15-49 (census x share)","Estimated ever-married women 15-49, urban","Estimated ever-married women 15-49, rural"))

dirdict <- data.frame(column = names(direct), definition = c(
 "District geocode","District","Division","Women in analytic sample","Clusters (PSUs) in district",
 "Unweighted depression cases","Unweighted anxiety cases","Unweighted co-occurrence cases",
 "Weighted depression prevalence (proportion)","Linearised SE","Design effect (SRS with replacement)",
 "Weighted anxiety prevalence","SE","Design effect","Weighted co-occurrence prevalence","SE","Design effect",
 "Sampling covariance of depression and anxiety estimates (for multivariate Fay-Herriot)",
 "CV of depression estimate (%)","CV of anxiety estimate (%)","CV of co-occurrence estimate (%)",
 "Sampling correlation of the two estimates","TRUE if 0 depression or 0 anxiety cases",
 "TRUE if no zero cases and CV < 30% for both"))

des <- svydesign(ids = ~cluster, strata = ~strata, weights = ~wt, data =
  mutate(clean, dep = as.numeric(depression == "Yes"), anx = as.numeric(anxiety == "Yes"),
         cad01 = as.numeric(cad == "Yes"), gad6 = as.numeric(gad7_score >= 6),
         mgad = gad7_score, mphq = phq9_score, rang = division == "Rangpur"), nest = TRUE)
nat <- svymean(~ dep + anx + cad01 + gad6 + mgad + mphq, des)
rg <- svymean(~ gad6 + dep, subset(des, rang))
valid <- data.frame(
 check = c("Depression PHQ-9 >= 10 (%)", "Anxiety GAD-7 >= 10 (%)", "Co-occurrence (%)", "GAD-7 >= 6 (%), BDHS report definition",
           "Mean GAD-7 score", "Mean PHQ-9 score", "Rangpur: GAD-7 >= 6 (%)", "Rangpur: depression (%)",
           "Census fix vs Poverty Map 2022 household population", "District map", "Raw file", "Analytic sample"),
 published = c("4.9 (Amin 2025; Sheoti 2024)", "4.1-4.5 (Hossain 2026; Haque 2025 tables)", "2.2 (Hossain 2026, currently married)",
               "19.5 (Amin 2025; Sheoti 2024)", "3.10 (Haque 2025)", "3.35 (Haque 2025)", "25.6 (Amin 2025)", "7.6 (Amin 2025)",
               "BBS report population per district", "64 districts", "30,078 women (IR)", "19,987 in module"),
 this_dataset = c(sprintf("%.2f", 100 * coef(nat)[1:4]), sprintf("%.2f", coef(nat)[5:6]), sprintf("%.1f", 100 * coef(rg)),
               "64 / 64 match after correction (58 / 64 before)", sprintf("%d polygons, all matched; 1 connected graph", nrow(aux)),
               format(nrow(raw), big.mark = ","), sprintf("%s (2 women excluded: all items refused)", format(nrow(clean), big.mark = ","))))

readme <- data.frame(item = c(
 "Study", "Prepared", "Files", "", "", "", "", "Outcomes", "", "Scoring", "Survey design", "Not asked of everyone",
 "Census correction", "Poverty", "Reproduce"),
 detail = c(
 "Joint Bayesian Small Area Estimation of district-level depression and anxiety among ever-married women 15-49, Bangladesh (BDHS 2022)",
 paste("R", R.version$major, ".", R.version$minor, "pipeline (R_pipeline folder), run on", format(Sys.Date())),
 "data/raw/BDHS2022_raw (.rds/.dta/.csv): 30,078 women, 143 original DHS variables, unchanged",
 "data/clean/BDHS2022_MH_clean (.rds/.dta/.csv): analytic sample, recoded variables (sheet Clean_variables)",
 "data/clean/district_auxiliary: 64 districts, census + poverty covariates (sheet District_auxiliary)",
 "data/clean/district_direct_estimates: design-based district estimates (sheet Direct_estimates)",
 "data/clean/district_map (.rds/.gpkg), district_adjacency.rds, district.graph (INLA), area_model_data.rds",
 "Depression = PHQ-9 >= 10 (Kroenke, Spitzer & Williams 2001); Anxiety = GAD-7 >= 10 (Spitzer, Kroenke, Williams & Lowe 2006); CAD = both",
 "Other recodes follow the Guide to DHS Statistics (DHS-8) where a DHS standard indicator exists",
 "Items coded 7 (refused) / 8 (don't know) treated as missing; 1-2 missing items prorated; >2 missing excluded (2 women)",
 "svydesign(ids = ~cluster, strata = ~strata, weights = ~wt, nest = TRUE)",
 "Husband, decision-making and pregnancy-pressure items: currently married only. BMI: biomarker sub-sample only",
 "BBS PHC 2022 admin-02 file: rows of 6 districts misplaced in sheets 1-3 (Cumilla, Cox's Bazar, Chapai Nawabganj, Joypurhat, Naogaon, Natore); corrected and verified",
 "Upper poverty line headcount 2022 (and SE, 2010) extracted from Poverty Map of Bangladesh 2022, Annex 1; extreme poverty only as a level (Annex 2)",
 "Open run_all.R in RStudio, set working directory to its folder, Source"))

writexl::write_xlsx(list(README = readme, Validation = valid, Clean_variables = dict, Raw_variables = rawdict,
                         District_auxiliary = auxdict, Direct_estimates = dirdict),
                    file.path(PIPE, "Codebook_BDHS2022_MH.xlsx"))
cat("CODEBOOK written:", file.path(PIPE, "Codebook_BDHS2022_MH.xlsx"), "\n")
