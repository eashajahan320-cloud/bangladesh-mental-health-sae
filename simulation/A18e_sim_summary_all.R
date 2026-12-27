# A18e - simulation summary for all seven methods: Direct, M1, M2, M3, M4, M5-sep, M5 (A18 + A18c + A18d).
# Same metrics and rules as A18b. Non-converged fits (after the pre-specified refit) drop that scenario x replicate x
# outcome for every method, so all methods are compared on the same simulated datasets. M3/M4 give no CAD estimate.
# Writes new files (T15*, S10*, Fig_simulation_all_models.png); the A18b outputs are left unchanged.
source("A00_setup.R")
SIM <- file.path(MOD, "sim"); YS <- c("dep", "anx", "cadi")
fa <- list.files(SIM, "^rep_S[1-4]_\\d+\\.rds$", full.names = TRUE)
fb <- list.files(SIM, "^extra_S[1-4]_\\d+\\.rds$", full.names = TRUE)
key <- function(f) sub("^(rep|extra)_", "", basename(f))
both <- intersect(key(fa), key(fb)); fa <- fa[key(fa) %in% both]; fb <- fb[key(fb) %in% both]
cat("replicates with all seven methods:", length(both), "\n")
LA <- lapply(fa, readRDS); LB <- lapply(fb, readRDS)
S <- rbind(do.call(rbind, lapply(LA, `[[`, "summ")), do.call(rbind, lapply(LB, `[[`, "summ")))
dgf <- function(L, f) bind_rows(lapply(seq_along(L), function(i) { x <- L[[i]]$diag; if (is.null(x$refit)) x$refit <- FALSE; cbind(x, file = key(f[i])) }))
DG <- bind_rows(dgf(LA, fa), dgf(LB, fb)); DG$refit[is.na(DG$refit)] <- FALSE
DG$scenario <- sub("(S[1-4])_.*", "\\1", DG$file); DG$rep <- as.integer(sub(".*_(\\d+)\\.rds", "\\1", DG$file))
DG$failed <- !is.finite(DG$max_rhat) | DG$max_rhat > 1.05
outs_of <- function(m) if (grepl("^M[12]_", m)) sub("^M[12]_", "", m) else if (m %in% c("M3", "M4")) c("dep", "anx") else YS
fail <- DG[DG$failed, ]
drop <- if (nrow(fail)) do.call(rbind, lapply(seq_len(nrow(fail)), function(i)
  data.frame(scenario = fail$scenario[i], rep = fail$rep[i], outcome = outs_of(fail$model[i])))) else NULL
FAIL <- DG |> group_by(scenario, model) |> summarise(fits = n(), failed = sum(failed), refitted = sum(refit))
if (!is.null(drop)) S <- anti_join(S, unique(drop), by = c("scenario", "rep", "outcome"))
MODS <- c("Direct", "M1", "M2", "M3", "M4", "M5sep", "M5")
S$model <- factor(S$model, MODS)
S$err <- 100 * (S$est - S$truth); S$cov <- S$lo <= S$truth & S$truth <= S$hi; S$width <- 100 * (S$hi - S$lo)
rep_m <- S |> group_by(scenario, rep, model, outcome) |>
  summarise(bias = mean(err), rmse = sqrt(mean(err^2)), mae = mean(abs(err)), coverage = 100 * mean(cov),
            width = mean(width), spearman = cor(est, truth, method = "spearman"),
            n_flag = sum(exceed > 0.8), ppv = ifelse(sum(exceed > 0.8, na.rm = TRUE) > 0, 100 * mean(true_high[which(exceed > 0.8)]), NA),
            sens = 100 * sum(exceed > 0.8 & true_high) / sum(true_high),
            false_low = sum(exceed < 0.2 & true_high), false_high = sum(exceed > 0.8 & !true_high))
mse <- function(x) sd(x, na.rm = TRUE) / sqrt(sum(!is.na(x)))
T <- rep_m |> group_by(scenario, model, outcome) |>
  summarise(R = n(), bias = mean(bias), rmse_mc = mse(rmse), rmse = mean(rmse), mae = mean(mae),
            cov_mc = mse(coverage), coverage = mean(coverage), width = mean(width), spearman = mean(spearman),
            n_flag = mean(n_flag), ppv = mean(ppv, na.rm = TRUE), sens = mean(sens), false_high = mean(false_high), false_low = mean(false_low)) |>
  group_by(scenario, outcome) |>
  mutate(rmse_vs_direct = 100 * (1 - rmse / rmse[model == "Direct"]), rmse_vs_M2 = 100 * (1 - rmse / rmse[model == "M2"])) |> ungroup()
T$outcome <- factor(T$outcome, YS); T <- T |> arrange(scenario, outcome, model)
# paired comparisons: share of replicates in which M5 has lower RMSE than each competitor, and mean RMSE difference
W <- rep_m |> select(scenario, rep, model, outcome, rmse) |> tidyr::pivot_wider(names_from = model, values_from = rmse)
for (m in setdiff(MODS, c("Direct", "M5"))) if (!m %in% names(W)) W[[m]] <- NA_real_
W <- W |> group_by(scenario, outcome) |>
  summarise(R = n(),
            M5_better_than_M1 = 100 * mean(M5 < M1), M5_better_than_M2 = 100 * mean(M5 < M2),
            M5_better_than_M3 = if (all(is.na(M3))) NA_real_ else 100 * mean(M5 < M3),
            M5_better_than_M4 = if (all(is.na(M4))) NA_real_ else 100 * mean(M5 < M4),
            M5_better_than_M5sep = 100 * mean(M5 < M5sep),
            diff_M5_minus_M4 = if (all(is.na(M4))) NA_real_ else mean(M5 - M4), mc_diff_M4 = if (all(is.na(M4))) NA_real_ else mse(M5 - M4),
            diff_M5_minus_M5sep = mean(M5 - M5sep), mc_diff_M5sep = mse(M5 - M5sep))
cat("replicates used:\n"); print(table(S$scenario[!duplicated(S[, c("scenario", "rep")])]))
cat("max R-hat by model:\n"); print(tapply(DG$max_rhat, DG$model, max), digits = 3)
cat("refitted fits:", sum(DG$refit), " | fits with R-hat > 1.05 after refit:", sum(DG$failed), "of", nrow(DG),
    " | total divergences:", sum(DG$divergences), "\n")
print(as.data.frame(T), digits = 3); print(as.data.frame(W), digits = 3); print(as.data.frame(FAIL))
write.csv(T, file.path(TAB, "T15_simulation_all_models.csv"), row.names = FALSE)
write.csv(W, file.path(TAB, "T15b_simulation_paired_all_models.csv"), row.names = FALSE)
write.csv(DG, file.path(TAB, "S10_simulation_diagnostics_all_models.csv"), row.names = FALSE)
write.csv(FAIL, file.path(TAB, "S10b_simulation_failures_all_models.csv"), row.names = FALSE)
saveRDS(list(T = T, W = W, DG = DG, FAIL = FAIL, drop = drop), file.path(MOD, "sim_summary_all_models.rds"))

# figure: RMSE and coverage, all methods (Okabe-Ito colour-blind-safe palette)
lab_o <- c(dep = "Depression", anx = "Anxiety", cadi = "CAD")
lab_s <- c(S1 = "S1: shared geography", S2 = "S2: independent geography", S3 = "S3: misspecified", S4 = "S4: area-level truth")
LABM <- c("Direct", "M1 (FH iid)", "M2 (FH BYM2)", "M3 (bivariate FH)", "M4 (FH shared)", "M5-sep", "M5")
COL <- setNames(c("#999999", "#CC79A7", "#E69F00", "#009E73", "#D55E00", "#56B4E9", "#0072B2"), LABM)
P <- T |> mutate(outcome = factor(lab_o[as.character(outcome)], lab_o), scenario = lab_s[scenario],
                 model = factor(model, MODS, LABM))
th <- theme_bw(base_size = 9) + theme(axis.text.x = element_text(angle = 40, hjust = 1), panel.grid.major.x = element_blank(),
  legend.position = "none", strip.background = element_rect(fill = "grey92"), plot.title = element_text(face = "bold"))
g1 <- ggplot(P, aes(model, rmse, fill = model)) + geom_col(width = 0.7, colour = "grey25", linewidth = 0.2) +
  geom_errorbar(aes(ymin = rmse - 1.96 * rmse_mc, ymax = rmse + 1.96 * rmse_mc), width = 0.2, linewidth = 0.3) +
  scale_fill_manual(values = COL, drop = FALSE) + scale_x_discrete(drop = FALSE) + scale_y_continuous(expand = expansion(mult = c(0, 0.06))) +
  facet_grid(scenario ~ outcome) + labs(x = NULL, y = "RMSE (percentage points)", title = "A. Accuracy (lower is better)") + th
g2 <- ggplot(P, aes(model, coverage, colour = model)) + geom_hline(yintercept = 95, linetype = 2, linewidth = 0.35, colour = "grey30") +
  geom_pointrange(aes(ymin = coverage - 1.96 * cov_mc, ymax = coverage + 1.96 * cov_mc), size = 0.3, linewidth = 0.5) +
  scale_colour_manual(values = COL, drop = FALSE) + scale_x_discrete(drop = FALSE) +
  facet_grid(scenario ~ outcome) + labs(x = NULL, y = "Coverage of 95% interval (%)", title = "B. Interval coverage (target 95%)") + th
ggsave(file.path(FIG, "Fig_simulation_all_models.png"), patchwork::wrap_plots(g1, g2, ncol = 1), width = 7.5, height = 11, dpi = 300)
cat("SUMMARY DONE\n")
