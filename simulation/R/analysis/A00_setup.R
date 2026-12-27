# A00_setup.R - shared settings for the analysis scripts (source from the analysis/ folder)
suppressPackageStartupMessages({
  library(dplyr); library(survey); library(ggplot2); library(sf); library(spdep)
})
options(survey.lonely.psu = "adjust", dplyr.summarise.inform = FALSE)
set.seed(20261023)
CLN  <- "../data/clean"
OUT  <- "out"; TAB <- file.path(OUT, "tables"); FIG <- file.path(OUT, "figures"); MOD <- file.path(OUT, "models")
for (p in c(TAB, FIG, MOD)) dir.create(p, recursive = TRUE, showWarnings = FALSE)

COVARS <- c("age3", "educ", "wealth", "residence", "division", "religion", "working", "media_weekly",
            "living_children3", "pregnant", "child_death", "terminated_preg", "child_marriage",
            "husband_educ", "husband_residence", "autonomy_all3", "wifebeat_justify_any", "barrier_any")
AUX <- c("poverty_upl_2022", "literacy7_female", "avg_hh_size", "neet15_24_female")

LAB <- c(age3 = "Age (years)", educ = "Education", wealth = "Wealth quintile", residence = "Residence",
         division = "Division", religion = "Religion", working = "Currently working",
         media_weekly = "Weekly media exposure", living_children3 = "Living children",
         pregnant = "Currently pregnant", child_death = "Ever had a child die",
         terminated_preg = "Ever had a terminated pregnancy", child_marriage = "Married before 18",
         husband_educ = "Husband's education", husband_residence = "Husband's residence",
         autonomy_all3 = "Participates in all 3 household decisions",
         wifebeat_justify_any = "Justifies wife-beating (any reason)",
         barrier_any = "Any barrier to accessing health care")

# main analysis sample (see A00_protocol.md)
load_sample <- function(which = c("main", "age18", "all")) {
  which <- match.arg(which)
  d <- readRDS(file.path(CLN, "BDHS2022_MH_clean.rds"))
  d <- d |> mutate(dep = as.integer(depression == "Yes"), anx = as.integer(anxiety == "Yes"),
                   cadi = as.integer(cad == "Yes"),
                   anx6 = as.integer(gad7_score >= 6), cad6 = as.integer(dep == 1 & gad7_score >= 6),
                   cat4 = factor(case_when(dep == 0 & anx == 0 ~ "Neither", dep == 1 & anx == 0 ~ "Depression only",
                                           dep == 0 & anx == 1 ~ "Anxiety only", TRUE ~ "Both"),
                                 levels = c("Neither", "Depression only", "Anxiety only", "Both")))
  main <- d$marital_status == "Currently married" & !is.na(d$husband_educ) & !is.na(d$husband_occupation)
  # main: aged 15-49, husband information complete (hence currently married); sensitivity: aged 18-49
  if (which == "main")  d <- d[main, ]
  if (which == "age18") d <- d[main & d$age >= 18, ]
  d <- droplevels(d)
  if (which == "age18") { levels(d$age3)[1] <- "18-24"; levels(d$age5)[1] <- "18-19" }
  d
}
des_of <- function(d) svydesign(ids = ~cluster, strata = ~strata, weights = ~wt, data = d, nest = TRUE)
