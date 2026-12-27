# install the R packages the simulation needs (binary packages from CRAN; skips those already installed)
lib <- Sys.getenv("R_LIBS_USER"); dir.create(lib, recursive = TRUE, showWarnings = FALSE); .libPaths(c(lib, .libPaths()))
pk <- c("dplyr", "survey", "ggplot2", "sf", "spdep", "car", "haven", "tidyr", "patchwork", "posterior", "StanHeaders", "rstan")
miss <- pk[!vapply(pk, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) install.packages(miss, lib = lib, repos = "https://cloud.r-project.org", dependencies = c("Depends", "Imports", "LinkingTo"))
ok <- vapply(pk, requireNamespace, logical(1), quietly = TRUE)
print(ok); if (!all(ok)) stop("packages failed to install: ", paste(pk[!ok], collapse = ", "))
cat("PACKAGES OK\n")
