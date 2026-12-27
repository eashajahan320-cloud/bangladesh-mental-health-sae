# A02 - Table 1 (characteristics), Table 2 (prevalence by characteristics), overlap, help-seeking
source("A00_setup.R")
d <- load_sample("main"); des <- des_of(d)
TVARS <- c("age5", COVARS[COVARS != "age3"])
LAB2 <- c(age5 = "Age (years)", LAB)

ci <- function(f, de) { r <- svyciprop(f, de, method = "logit"); c(100 * coef(r), 100 * attr(r, "ci")) }

# national prevalence
nat <- do.call(rbind, lapply(c(dep = "dep", anx = "anx", cad = "cadi", anx6 = "anx6", any = "any_cmd"), function(v) {
  f <- if (v == "any_cmd") ~I(any_cmd == "Yes") else as.formula(paste0("~I(", v, " == 1)"))
  x <- ci(f, des); data.frame(outcome = v, n_cases = if (v == "any_cmd") sum(d$any_cmd == "Yes") else sum(d[[v]]),
                              prev = x[1], lo = x[2], hi = x[3])
}))
nat$deff <- sapply(c("dep","anx","cadi","anx6"), function(v) deff(svymean(as.formula(paste0("~", v)), des, deff = "replace")))[c(1:4, NA)]
print(nat, digits = 4); write.csv(nat, file.path(TAB, "T0_national_prevalence.csv"), row.names = FALSE)

# Table 1 and Table 2
rows <- list()
for (v in TVARS) {
  p_tab <- setNames(sapply(c("dep", "anx", "cadi"), function(y)
    unname(svychisq(as.formula(paste0("~", y, "+", v)), des, statistic = "F")$p.value)), c("dep", "anx", "cadi"))
  wpct <- prop.table(svytable(as.formula(paste0("~", v)), des)) * 100
  for (lv in levels(d[[v]])) {
    sub <- subset(des, get(v) == lv)
    r <- data.frame(variable = LAB2[v], var = v, level = lv, n = sum(d[[v]] == lv, na.rm = TRUE),
                    wpct = as.numeric(wpct[lv]))
    for (y in c("dep", "anx", "cadi")) {
      x <- ci(as.formula(paste0("~I(", y, " == 1)")), sub)
      r[[paste0(y, "_prev")]] <- x[1]; r[[paste0(y, "_lo")]] <- x[2]; r[[paste0(y, "_hi")]] <- x[3]
      r[[paste0(y, "_p")]] <- if (lv == levels(d[[v]])[1]) unname(p_tab[y]) else NA
    }
    rows[[length(rows) + 1]] <- r
  }
}
T12 <- do.call(rbind, rows); rownames(T12) <- NULL
write.csv(T12, file.path(TAB, "T1_T2_characteristics_prevalence.csv"), row.names = FALSE)
cat("Table rows:", nrow(T12), "\n")

# overlap and four categories
ov <- data.frame(
  quantity = c("P(anxiety | depression)", "P(depression | anxiety)", "Neither", "Depression only", "Anxiety only", "Both"),
  pct = c(100 * coef(svyciprop(~I(anx == 1), subset(des, dep == 1))),
          100 * coef(svyciprop(~I(dep == 1), subset(des, anx == 1))),
          100 * as.numeric(prop.table(svytable(~cat4, des)))))
or_tab <- svytable(~dep + anx, des); ov_or <- (or_tab[2,2] * or_tab[1,1]) / (or_tab[1,2] * or_tab[2,1])
ov <- rbind(ov, data.frame(quantity = c("Weighted odds ratio depression-anxiety", "Phi (tetrachoric not used)"),
                           pct = c(ov_or, cor(d$dep, d$anx))))
print(ov, digits = 4); write.csv(ov, file.path(TAB, "T3_overlap.csv"), row.names = FALSE)

# help-seeking among women with depression or anxiety (descriptive)
hs <- subset(des, any_cmd == "Yes" & !is.na(mh_sought_help))
hsr <- data.frame(group = c("Depression or anxiety", "Depression", "Anxiety", "Both"),
                  n = c(sum(d$any_cmd == "Yes" & !is.na(d$mh_sought_help)), sum(d$dep == 1 & !is.na(d$mh_sought_help)),
                        sum(d$anx == 1 & !is.na(d$mh_sought_help)), sum(d$cadi == 1 & !is.na(d$mh_sought_help))),
                  rbind(ci(~I(mh_sought_help == "Yes"), hs),
                        ci(~I(mh_sought_help == "Yes"), subset(des, dep == 1 & !is.na(mh_sought_help))),
                        ci(~I(mh_sought_help == "Yes"), subset(des, anx == 1 & !is.na(mh_sought_help))),
                        ci(~I(mh_sought_help == "Yes"), subset(des, cadi == 1 & !is.na(mh_sought_help)))))
names(hsr)[3:5] <- c("pct", "lo", "hi"); print(hsr, digits = 3)
write.csv(hsr, file.path(TAB, "T4_help_seeking.csv"), row.names = FALSE)
# who was asked the help-seeking question
print(table(asked = !is.na(d$mh_sought_help), any = d$any_cmd))
