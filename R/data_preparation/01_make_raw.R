# =============================================================================
# 01_make_raw.R  -  STEP 1: RAW DATASET
# Takes selected variables from the original BDHS 2022 files WITHOUT recoding.
# Output: data/raw/BDHS2022_raw.rds (+ .dta, .csv)  -> all 30,078 women
# =============================================================================
source("00_config.R")   # run with the working directory set to the R_pipeline folder

ir_vars <- c(
  # identifiers & survey design
  "caseid","v000","v001","v002","v003","v005","v008","v021","v022","v023","v024","v025","sdist","sqtype","seligbm",
  # mental-health module: GAD-7 (mth1-7), PHQ-9 (mth8-16), DHS scores, care seeking
  paste0("mth", 1:16), "mth22","mth23","mth24","mth17","mth19","mth20","mth21","smth6",
  # socio-demographic
  "v012","v013","v106","v107","v133","v149","s113","s114","v130","v045c","v104","v105",
  "v157","v158","v159","v169a","v169b","v169c","v170","v171a","v481","s1115a",
  "v714","v716","v717","v731","v741","v739",
  # reproductive
  "v201","v206","v207","v212","v213","v214","v218","v222","v225","v226","v228","v245",
  "v302a","v313","v367","v613","v627","v628","v629","v636","v445",
  # marital
  "v501","v502","s111a","v503","v504","s709a","v511","v512","v531","v527","v528","v536","s723a",
  "v701","v704","v704a","v705","v715","v729","v730",
  # empowerment / gender norms / access to care
  "v743a","v743b","v743d","v743f","v744a","v744b","v744c","v744d","v744e","v812",
  "v745a","v745b","v467b","v467c","v467d","v467f","s716a","s716c","s716d","s716e","s716f",
  # household
  "v136","v137","v150","v151","v152","v190","v191","v190a")

ir <- read_dta(file.path(DHS_DIR, "BDIR81DT", "BDIR81FL.DTA"), col_select = all_of(ir_vars))
hr <- read_dta(file.path(DHS_DIR, "BDHR81DT", "BDHR81FL.DTA"),
               col_select = c(hv001, hv002, hv009, hv216, sh130a)) |>
  rename(v001 = hv001, v002 = hv002)

# displaced cluster GPS (DHS keeps every point inside its true district)
ge <- foreign::read.dbf(file.path(DHS_DIR, "BDGE81FL", "BDGE81FL.dbf"), as.is = TRUE) |>
  transmute(v001 = as.numeric(DHSCLUST), LATNUM, LONGNUM, URBAN_RURA)
var_label(ge) <- list(LATNUM = "Cluster latitude (displaced)", LONGNUM = "Cluster longitude (displaced)",
                      URBAN_RURA = "GPS file urban/rural")

raw <- ir |>
  left_join(hr, by = c("v001", "v002"), relationship = "many-to-one") |>
  left_join(ge, by = "v001", relationship = "many-to-one")

stopifnot(nrow(raw) == 30078, sum(raw$sqtype == 1) == 19987)

saveRDS(raw, file.path(RAW_DIR, "BDHS2022_raw.rds"))
write_dta(raw, file.path(RAW_DIR, "BDHS2022_raw.dta"))
write.csv(zap_labels(raw), file.path(RAW_DIR, "BDHS2022_raw.csv"), row.names = FALSE, na = "")
cat("RAW:", nrow(raw), "women x", ncol(raw), "variables saved to", RAW_DIR, "\n")
