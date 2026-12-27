# A08b - target population per district (currently married women 15-49) for aggregation and case counts:
# census 2022 ever-married females 10+ x BDHS 2022 household-roster (PR) weighted share currently married aged 15-49
source("A00_setup.R"); library(haven)
pr <- read_dta("../../BD_2022_DHS/BDPR81DT/BDPR81FL.DTA",
               col_select = c(hv005, hv104, hv105, hv115, shdist)) |> zap_labels()
sh <- pr |> filter(hv104 == 2, hv105 >= 10, hv105 < 98, hv115 %in% c(1, 3, 4)) |>
  group_by(district_code = shdist) |>
  summarise(share_cm15_49 = sum(hv005 * (hv105 >= 15 & hv105 <= 49 & hv115 == 1)) / sum(hv005), n_roster = n())
aux <- read.csv(file.path(CLN, "district_auxiliary.csv"))
tp <- aux |> select(district_code, district_bbs, division_bbs, ever_married_females_10plus) |>
  left_join(sh, by = "district_code") |> mutate(target_pop = round(ever_married_females_10plus * share_cm15_49))
stopifnot(nrow(tp) == 64, !anyNA(tp$target_pop))
saveRDS(tp, file.path(MOD, "target_population.rds"))
cat("target population (currently married women 15-49), national:", format(sum(tp$target_pop), big.mark = ","),
    "| share range:", round(range(tp$share_cm15_49), 3), "| roster n min:", min(tp$n_roster), "\n")
