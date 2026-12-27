# =============================================================================
# run_all.R  -  runs the whole data pipeline in order.
# In RStudio: open this file, Session > Set Working Directory > To Source File Location, then Source.
# Run from the folder that holds the DHS and BBS input files, or set the ISRAT_ROOT environment variable (see 00_config.R).
# =============================================================================
steps <- c("01_make_raw.R", "02_make_clean.R", "03_district_auxiliary.R", "04_direct_estimates.R")
for (s in steps) { cat("\n====", s, "====\n"); source(s, echo = FALSE) }
cat("\n==== 05_spatial_inputs.R (needs district boundary file) ====\n")
tryCatch(source("05_spatial_inputs.R"), error = function(e) message("Step 5 skipped: ", conditionMessage(e)))
cat("\n==== 06_codebook.R ====\n"); source("06_codebook.R")
