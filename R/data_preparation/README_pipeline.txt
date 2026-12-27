BDHS 2022 DEPRESSION AND ANXIETY DATASETS (R PIPELINE)
Joint Bayesian Small Area Estimation of district-level depression and anxiety among
ever-married women aged 15-49, Bangladesh. Israt Jahan, MSc, Department of Statistics, NSTU.
=========================================================================================

1. RAW DATASET      data/raw/BDHS2022_raw (.rds, .dta, .csv)
   All 30,078 ever-married women in the BDHS 2022 women's file (BDIR81FL), 143 variables,
   original DHS codes, NOTHING recoded. Adds household crowding/land (BDHR81FL) and the
   displaced cluster GPS points (BDGE81FL). Verified identical to the DHS source file.

2. CLEAN DATASET    data/clean/BDHS2022_MH_clean (.rds, .dta, .csv)
   19,985 women who completed the mental-health module (19,987 asked; 2 excluded because
   they refused or answered "don't know" to all GAD-7 and PHQ-9 items). 113 variables.
   Every variable: label, values, source rule and reference in Codebook_BDHS2022_MH.xlsx.

   Outcomes (international standard cut-offs):
     depression = PHQ-9 >= 10   (Kroenke, Spitzer & Williams 2001)
     anxiety    = GAD-7 >= 10   (Spitzer, Kroenke, Williams & Lowe 2006)
     cad        = both
   Scoring: items 0-3; refused/don't know = missing; 1-2 missing items prorated;
   more than 2 missing = excluded. DHS's own scores kept as gad7_score_dhs / phq9_score_dhs.
   Other indicators follow the Guide to DHS Statistics (DHS-8) where one exists.

   Survey design (always use it):
     svydesign(ids = ~cluster, strata = ~strata, weights = ~wt, data = d, nest = TRUE)

3. DISTRICT FILES   data/clean/
   district_auxiliary        64 districts: census 2022 covariates (corrected), poverty
                             (Poverty Map of Bangladesh 2022), estimated ever-married women 15-49
   district_direct_estimates survey-weighted prevalence, SE, CV, design effect, cases,
                             depression-anxiety sampling covariance
   district_map (.rds/.gpkg), district_adjacency.rds, district.graph (R-INLA), area_model_data.rds
   BBS_PHC2022_district_full_corrected.csv  all 445 census columns after correction

4. HOW TO REPRODUCE
   Keep this folder inside "Israt MSCPAPER". Open run_all.R in RStudio,
   Session > Set Working Directory > To Source File Location, then Source.
   Packages: haven, dplyr, readxl, survey, labelled, sf, spdep, writexl. Tested on R 4.3.3.
   Steps: 01 raw > 02 clean > 03 district auxiliary > 04 direct estimates > 05 map > 06 codebook.

5. CORRECTIONS MADE TO SOURCE DATA (details in the codebook)
   - BBS census admin-02 file: in its first three sheets, values for Cumilla, Cox's Bazar,
     Chapai Nawabganj, Joypurhat, Naogaon and Natore sit in the wrong rows. Corrected;
     confirmed against five other census sheets and the populations printed in the
     Poverty Map 2022 report (64/64 districts match after correction, 58/64 before).
   - Poverty Map 2022 publishes numeric district rates only for the upper poverty line;
     extreme poverty is given as Low/Moderate/High levels only.
