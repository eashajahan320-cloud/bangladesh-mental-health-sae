#!/bin/bash
# Creates work/, the folder layout the scripts were written for:
#   work/analysis/        R analysis and simulation scripts
#   work/analysis/stan/   Stan models
#   work/data/clean/      cleaned data (copy the output of R/data_preparation here)
#   work/*.sh             shell scripts that run the fits and the simulation
set -e
cd "$(dirname "$0")"
mkdir -p work/analysis/stan work/data/clean work/logs work/rlib
cp R/analysis/*.R simulation/*.R work/analysis/
cp stan/*.stan work/analysis/stan/
cp simulation/*.sh work/
echo "work/ is ready. Copy the cleaned data into work/data/clean/ before running the analysis."
