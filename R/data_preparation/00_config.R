# =============================================================================
# 00_config.R  -  paths and packages (edit ROOT only if your folder moves)
# Project: Joint Bayesian SAE of district-level depression and anxiety,
#          ever-married women 15-49, BDHS 2022
# =============================================================================
ROOT <- Sys.getenv("ISRAT_ROOT", getwd())
ROOT <- path.expand(ROOT)

DHS_DIR  <- file.path(ROOT, "BD_2022_DHS")   # folder holding the BDHS 2022 IR and PR files
BBS_FILE <- file.path(ROOT, "bangladesh_bbs_population-and-housing-census-dataset_2022_admin-02.xlsx")
PIPE     <- file.path(ROOT, "R_pipeline")
RAW_DIR  <- file.path(PIPE, "data", "raw")
CLN_DIR  <- file.path(PIPE, "data", "clean")
ADD_DIR  <- file.path(PIPE, "inputs_to_add")       # poverty table + district shapefile go here
for (d in c(RAW_DIR, CLN_DIR, ADD_DIR)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

pkgs <- c("haven", "dplyr", "readxl", "survey", "labelled")
miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) install.packages(miss)
suppressPackageStartupMessages({
  library(haven); library(dplyr); library(readxl); library(survey); library(labelled)
})
options(survey.lonely.psu = "adjust", dplyr.summarise.inform = FALSE)

# International standard cut-offs (Kroenke et al. 2001; Spitzer et al. 2006)
PHQ9_CUT <- 10
GAD7_CUT <- 10
