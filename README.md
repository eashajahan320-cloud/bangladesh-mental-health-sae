# District-level depressive and anxiety symptoms among married women in Bangladesh

Code and aggregate results for the article:

> District-level prevalence of depressive and anxiety symptoms and their co-occurrence among currently married women in Bangladesh: a Bayesian small area estimation study of the 2022 Demographic and Health Survey.

The analysis estimates the district prevalence of depressive symptoms (PHQ-9 ≥ 10), anxiety symptoms (GAD-7 ≥ 10) and their co-occurrence among 18,917 currently married women aged 15–49 years in the Bangladesh Demographic and Health Survey (BDHS) 2022. It uses a joint cluster-level Bayesian small area model fitted in Stan, compared with the direct estimator and five alternative models in a simulation on the survey design.

## Repository structure

| Folder | Contents |
|---|---|
| `R/data_preparation/` | Builds the analytic sample, district covariates, direct estimates and the district neighbourhood graph from the raw BDHS and census files |
| `R/analysis/` | Descriptive tables, survey-weighted regression, model data, model fitting, weighting checks and review checks |
| `stan/` | Stan model code: area-level univariate and bivariate models, the joint cluster-level model and its extended version used for the review checks |
| `simulation/` | Simulation of the four scenarios, refits, summaries and the shell scripts that run them |
| `figures/` | Figures of the article (`main/`) and of Additional file 1 (`supplementary/`) |
| `results/` | Aggregate results only. `district_dataset/` holds the main district-level dataset (64 districts: direct and model estimates with 95% credible intervals, probability of exceeding the national prevalence, estimated numbers of affected women, model components and district covariates) as CSV, Excel and GeoJSON, with a data dictionary. Other folders hold descriptive tables, simulation summaries and model checks |
| `data/` | How to obtain the data. No survey data are included |

## Data

The BDHS 2022 microdata cannot be redistributed. See `data/README.md` for how to request them and where to place them. The repository contains no individual-level data and no saved model fits.

## How to reproduce the analysis

1. Request the data and place the files as described in `data/README.md`.
2. Run `Rscript R/data_preparation/run_all.R` from the folder that holds the input files (or set the `ISRAT_ROOT` environment variable to that folder). This writes the cleaned files to `R_pipeline/data/clean/`.
3. Run `bash setup_workspace.sh`. It creates `work/`, the folder layout the scripts were written for: `work/analysis/` holds the R and simulation scripts with `stan/` inside it, the shell scripts sit in `work/`, and the cleaned data go to `work/data/clean/`. Copy the contents of `R_pipeline/data/clean/` into `work/data/clean/`.
4. In `work/analysis/`, run `R_LIBS_USER=../rlib Rscript install_packages.R` and `R_LIBS_USER=../rlib Rscript precompile.R`, then the scripts `A02` to `A08b` in order (keep `R_LIBS_USER=../rlib` on each command). The shell scripts set this library path themselves.
5. Fit the models with `Rscript A09_fit.R <model>`, where `<model>` is one of `M1_dep`, `M1_anx`, `M1_cadi`, `M2_dep`, `M2_anx`, `M2_cadi`, `M3`, `M4`, `M5sep` or `M5` (four chains, 2,000 iterations).
6. Run `Rscript A25_review_diagnostics.R` for the weighting and urban-share checks, and `bash ../run_review_checks.sh` for the weighted refit, the spatially structured refit and the posterior predictive checks.

### Simulation

From `work/`, run in order:

1. `bash run_sim100.sh` for scenarios S1 to S3 with the direct estimator, M2, M5-sep and M5
2. `bash run_extra.sh` for M1, M3 and M4 on the same simulated data
3. `bash run_s4.sh` for scenario S4, generated from the area-level model
4. `bash run_s4_refits.sh` for the S4 fits that needed a refit

Each script can be stopped and restarted; it continues where it left off. Replicate r of scenario s uses the seed 100000 × (index of s) + r, so every simulated data set can be regenerated exactly. The full simulation takes several days on a laptop.

## Software

R 4.3 or later. `R/analysis/install_packages.R` installs dplyr, survey, ggplot2, sf, spdep, car, haven, tidyr, patchwork, posterior and rstan; `R/data_preparation/00_config.R` also needs readxl and labelled. A C++ toolchain is needed for Stan.

## Citation

Please cite the article if you use this code. The citation will be added here after publication.

## Licence

Code: MIT licence (see `LICENSE`). Aggregate results and figures: CC BY 4.0. The district boundaries in the GeoJSON file come from the OCHA Common Operational Dataset (Humanitarian Data Exchange) and keep its licence and attribution.
