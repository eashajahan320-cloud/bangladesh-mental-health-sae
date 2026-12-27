# A03 - survey-weighted logistic regression (crude and adjusted ORs), diagnostics
source("A00_setup.R"); library(car)
d <- load_sample("main"); des <- des_of(d)
rhs <- paste(COVARS, collapse = " + ")

tidy_or <- function(m, keep = NULL) {
  b <- coef(m); V <- vcov(m); se <- sqrt(diag(V)); df <- degf(m$survey.design) - length(b) + 1
  q <- qt(0.975, df = m$df.residual)
  data.frame(term = names(b), or = exp(b), lo = exp(b - q * se), hi = exp(b + q * se),
             p = 2 * pt(-abs(b / se), df = m$df.residual))[-1, ]
}
wald_p <- function(m, v) { r <- tryCatch(regTermTest(m, as.formula(paste0("~", v)), method = "Wald"), error = function(e) NULL)
  if (is.null(r)) NA else as.numeric(r$p) }

# weighted AUC (Mann-Whitney with weights)
wauc <- function(p, y, w) {
  o <- order(p); p <- p[o]; y <- y[o]; w <- w[o]
  wp <- w * y; wn <- w * (1 - y)
  cn <- cumsum(wn) - wn / 2
  # ties handled approximately by averaging within identical p
  tp <- tapply(seq_along(p), p, function(i) i)
  s <- 0; cum_neg <- 0
  for (g in tp) { s <- s + sum(wp[g]) * (cum_neg + sum(wn[g]) / 2); cum_neg <- cum_neg + sum(wn[g]) }
  s / (sum(wp) * sum(wn))
}
# Archer-Lemeshow (2006) design-adjusted goodness of fit
archer_lemeshow <- function(m, dd, g = 10) {
  dd$r <- m$y - fitted(m); dd$grp <- cut(fitted(m), unique(quantile(fitted(m), 0:g / g)), include.lowest = TRUE)
  dsg <- des_of(dd); f <- svyglm(r ~ grp, design = dsg); t <- regTermTest(f, ~grp)
  c(F = as.numeric(t$Ftest), df1 = t$df, df2 = t$ddf, p = as.numeric(t$p))
}

res <- list(); diag_rows <- list(); fits <- list()
for (y in c("dep", "anx", "cadi")) {
  # crude
  cr <- do.call(rbind, lapply(COVARS, function(v) {
    m <- svyglm(as.formula(paste(y, "~", v)), design = des, family = quasibinomial())
    t <- tidy_or(m); t$var <- v; t$p_var <- wald_p(m, v); t }))
  names(cr)[2:5] <- paste0("cor_", c("or", "lo", "hi", "p")); names(cr)[7] <- "cor_p_var"
  ma <- svyglm(as.formula(paste(y, "~", rhs)), design = des, family = quasibinomial())
  fits[[y]] <- ma
  ad <- tidy_or(ma); names(ad)[2:5] <- paste0("aor_", c("or", "lo", "hi", "p"))
  ad$aor_p_var <- NA
  for (v in COVARS) ad$aor_p_var[startsWith(ad$term, v)][1] <- wald_p(ma, v)
  t <- merge(cr, ad, by = "term", all = TRUE, sort = FALSE); t$outcome <- y
  res[[y]] <- t
  # diagnostics
  vif <- car::vif(glm(as.formula(paste(y, "~", rhs)), data = d, family = binomial()))
  al <- archer_lemeshow(ma, d)
  diag_rows[[y]] <- data.frame(outcome = y, n = nrow(model.frame(ma)), events = sum(ma$y),
                               max_gvif_adj = round(max(vif[, 3]^2), 2), worst_var = rownames(vif)[which.max(vif[, 3])],
                               auc_weighted = round(wauc(fitted(ma), ma$y, weights(des)), 3),
                               AL_F = round(al["F"], 3), AL_p = round(al["p"], 3))
}
OR <- do.call(rbind, res); DG <- do.call(rbind, diag_rows)
write.csv(OR, file.path(TAB, "T5_logistic_OR.csv"), row.names = FALSE)
write.csv(DG, file.path(TAB, "T5b_model_diagnostics.csv"), row.names = FALSE)
saveRDS(fits, file.path(MOD, "svyglm_adjusted.rds"))
print(DG)
print(subset(OR, outcome == "dep")[, c("term", "cor_or", "aor_or", "aor_lo", "aor_hi", "aor_p")], digits = 3)
