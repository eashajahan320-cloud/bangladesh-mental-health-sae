# Data

No survey data are included in this repository.

## BDHS 2022

The Bangladesh Demographic and Health Survey 2022 microdata are distributed by the DHS Program. Register at https://dhsprogram.com, request access to the Bangladesh 2022 survey, and download the Stata files of:

- the individual (women's) recode, `BDIR81DT`
- the household recode, `BDHR81DT`
- the household member recode, `BDPR81DT`
- the GPS (geographic) dataset, `BDGE81FL`

Place them in a folder named `BD_2022_DHS/`, keeping the DHS folder names, inside the folder from which you run `R/data_preparation/run_all.R`.

## District data

- Population and Housing Census 2022, district tables (Bangladesh Bureau of Statistics), saved as the Excel file named in `R/data_preparation/00_config.R`
- Poverty Map of Bangladesh 2022 (Bangladesh Bureau of Statistics), district poverty headcount rates, saved in `R_pipeline/inputs_to_add/`
- District boundaries: OCHA Common Operational Dataset for Bangladesh (COD-AB), https://data.humdata.org/dataset/cod-ab-bgd, saved in `R_pipeline/inputs_to_add/`

The data preparation scripts list the exact file and variable names they expect.
