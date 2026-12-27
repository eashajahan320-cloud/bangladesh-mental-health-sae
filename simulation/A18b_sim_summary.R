# A18b - summarise the simulation study (A18): bias, RMSE, coverage, interval width, rank agreement and
# high-burden classification accuracy against the known truth; Monte Carlo SEs from replicate-level metrics
source("A00_setup.R")
SIM <- file.path(MOD, "sim")
fs <- list.files(SIM, "^rep_S[123]_\\d+\\.rds$", full.names = TRUE)
L <- lapply(fs, readRDS)
S <- do.call(rbind, lapply(L, `[[`, "summ"))
DG <- bind_rows(lapply(seq_along(L), function(i) cbind(L[[i]]$diag, file = basename(fs[i])))); if (is.null(DG$refit)) DG$refit <- FALSE; DG$refit[is.na(DG$refit)] <- FALSE
DG$scenario <- sub("rep_(S[123])_.*", "\\1", DG$file); DG$rep <- as.integer(sub(".*_(\\d+)\\.rds", "\\1", DG$file))
DG$failed <- DG$max_rhat > 1.05
# non-converged fits (after the pre-specified refit) are reported, and the scenario x outcome replicate is dropped
# for all models so that every method is compared on the same simulated datasets
fail <- DG[DG$failed, ]
drop <- do.call(rbind, lapply(seq_len(nrow(fail)), function(i) { m <- fail$model[i]
  data.frame(scenario = fail$scenario[i], rep = fail$rep[i], outcome = if (startsWith(m, "M2_")) sub("M2_", "", m) else c("dep", "anx", "cadi")) }))
FAIL <- DG |> mutate(fam = sub("_.*", "", model)) |> group_by(scenario, model) |> summarise(fits = n(), failed = sum(failed), refitted = sum(refit))
if (!is.null(drop)) S <- anti_join(S, drop, by = c("scenario", "rep", "outcome"))
S$model <- factor(S$model, c("Direct", "M2", "M5sep", "M5"))
S$err <- 100 * (S$est - S$truth); S$cov <- S$lo <= S$truth & S$truth <= S$hi; S$width <- 100 * (S$hi - S$lo)

# replicate-level metrics, then mean and Monte Carlo SE over replicates
rep_m <- S |> group_by(scenario, rep, model, outcome) |>
  summarise(bias = mean(err), rmse = sqrt(mean(err^2)), mae = mean(abs(err)), coverage = 100 * mean(cov),
            width = mean(width), spearman = cor(est, truth, method = "spearman"),
            n_flag = sum(exceed > 0.8), ppv = ifelse(sum(exceed > 0.8) > 0, 100 * mean(true_high[exceed > 0.8]), NA),
            sens = 100 * sum(exceed > 0.8 & true_high) / sum(true_high),
            false_low = sum(exceed < 0.2 & true_high), false_high = sum(exceed > 0.8 & !true_high))
mse <- function(x) sd(x, na.rm = TRUE) / sqrt(sum(!is.na(x)))
T <- rep_m |> group_by(scenario, model, outcome) |>
  summarise(R = n(), bias = mean(bias), rmse_mc = mse(rmse), rmse = mean(rmse), mae = mean(mae),
            cov_mc = mse(coverage), coverage = mean(coverage), width = mean(width), spearman = mean(spearman),
            n_flag = mean(n_flag), ppv = mean(ppv, na.rm = TRUE), sens = mean(sens), false_high = mean(false_high), false_low = mean(false_low)) |>
  group_by(scenario, outcome) |>
  mutate(rmse_vs_direct = 100 * (1 - rmse / rmse[model == "Direct"]), rmse_vs_M2 = 100 * (1 - rmse / rmse[model == "M2"])) |> ungroup()
T$outcome <- factor(T$outcome, c("dep", "anx", "cadi")); T <- T |> arrange(scenario, outcome, model)
# paired comparison of M5 against M5-sep and M2 (share of replicates in which M5 has lower RMSE)
W <- rep_m |> select(scenario, rep, model, outcome, rmse) |> tidyr::pivot_wider(names_from = model, values_from = rmse) |>
  group_by(scenario, outcome) |>
  summarise(R = n(), M5_better_than_M5sep = 100 * mean(M5 < M5sep), M5_better_than_M2 = 100 * mean(M5 < M2),
            mean_diff_M5_minus_M5sep = mean(M5 - M5sep), mc_diff = mse(M5 - M5sep))
CA <- do.call(rbind, lapply(L, function(x) data.frame(scenario = x$summ$scenario[1], cor_ae = x$cor_ae)))
cat("replicates:", table(S$scenario[!duplicated(S[, c("scenario", "rep")])]), "\n")
cat("true depression-anxiety area-effect correlation, mean by scenario:\n"); print(tapply(CA$cor_ae, CA$scenario, mean), digits = 2)
cat("max R-hat by model:\n"); print(tapply(DG$max_rhat, DG$model, max), digits = 3)
cat("refitted fits:", sum(DG$refit), "\n"); cat("fits with R-hat > 1.05:", sum(DG$max_rhat > 1.05), "of", nrow(DG), "| total divergences:", sum(DG$divergences), "\n")
print(as.data.frame(T), digits = 3); print(as.data.frame(W), digits = 3)
write.csv(T, file.path(TAB, "T14_simulation.csv"), row.names = FALSE)
write.csv(W, file.path(TAB, "T14b_simulation_paired.csv"), row.names = FALSE)
write.csv(DG, file.path(TAB, "S9_simulation_diagnostics.csv"), row.names = FALSE); write.csv(FAIL, file.path(TAB, "S9b_simulation_failures.csv"), row.names = FALSE); print(as.data.frame(FAIL))
saveRDS(list(T = T, W = W, cor_ae = CA, DG = DG, FAIL = FAIL, drop = drop), file.path(MOD, "sim_summary.rds"))

# figure: RMSE and 95% coverage by model
lab_o <- c(dep = "Depression", anx = "Anxiety", cadi = "CAD")
lab_s <- c(S1 = "S1: shared geography", S2 = "S2: independent geography", S3 = "S3: misspecified")
P <- T |> mutate(outcome = factor(lab_o[as.character(outcome)], lab_o), scenario = lab_s[scenario],
                 model = factor(model, c("Direct", "M2", "M5sep", "M5"), c("Direct", "M2 (FH BYM2)", "M5-sep", "M5")))
# Okabe-Ito colour-blind-safe palette, one fixed colour per method (M5 strongest)
COL <- c("Direct" = "#999999", "M2 (FH BYM2)" = "#E69F00", "M5-sep" = "#56B4E9", "M5" = "#0072B2")
th <- theme_bw(base_size = 9) + theme(axis.text.x = element_text(angle = 30, hjust = 1), panel.grid.major.x = element_blank(),
  legend.position = "none", strip.background = element_rect(fill = "grey92"), plot.title = element_text(face = "bold"))
g1 <- ggplot(P, aes(model, rmse, fill = model)) + geom_col(width = 0.68, colour = "grey25", linewidth = 0.2) +
  geom_errorbar(aes(ymin = rmse - 1.96 * rmse_mc, ymax = rmse + 1.96 * rmse_mc), width = 0.2, linewidth = 0.3) +
  scale_fill_manual(values = COL) + scale_y_continuous(expand = expansion(mult = c(0, 0.06))) +
  facet_grid(scenario ~ outcome) + labs(x = NULL, y = "RMSE (percentage points)", title = "A. Accuracy (lower is better)") + th
g2 <- ggplot(P, aes(model, coverage, colour = model)) + geom_hline(yintercept = 95, linetype = 2, linewidth = 0.35, colour = "grey30") +
  geom_pointrange(aes(ymin = coverage - 1.96 * cov_mc, ymax = coverage + 1.96 * cov_mc), size = 0.35, linewidth = 0.5) +
  scale_colour_manual(values = COL) +
  facet_grid(scenario ~ outcome) + labs(x = NULL, y = "Coverage of 95% interval (%)", title = "B. Interval coverage (target 95%)") + th
ggsave(file.path(FIG, "Fig_simulation.png"), patchwork::wrap_plots(g1, g2, ncol = 1), width = 7, height = 10.5, dpi = 300)
