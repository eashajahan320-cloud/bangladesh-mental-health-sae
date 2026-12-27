#!/bin/bash
# Scenario S4 ("area-level truth"), added after review. Run AFTER run_sim100.sh and run_extra.sh.
# Resumable: rerun the same command to continue. S1-S3 results are not changed.
cd "$(dirname "$0")"; ROOT="$PWD"; LOG="$ROOT/progress_s4.log"
say() { echo "$(date '+%Y-%m-%d %H:%M')  $*" | tee -a "$LOG"; }
RS=$(command -v Rscript || echo /Library/Frameworks/R.framework/Resources/bin/Rscript)
export LC_ALL=en_US.UTF-8 R_LIBS_USER="$ROOT/rlib" R_LIBS="$ROOT/rlib" ITER=1000
NC=$(sysctl -n hw.ncpu 2>/dev/null || nproc); PAR=$(( NC / 2 )); [ $PAR -lt 1 ] && PAR=1
mkdir -p logs RESULTS_S1_S3_backup; cp -n RESULTS_ALL_MODELS/* RESULTS_S1_S3_backup/ 2>/dev/null
cd analysis
say "START S4  cores: $NC  parallel: $PAR"
if [ ! -f out/models/fit_M4_main.rds ]; then
  ITER=2000 "$RS" A09_fit.R M4 > ../logs/log_fit_M4.txt 2>&1 || { say "ERROR fitting M4, see logs/log_fit_M4.txt"; exit 1; }
fi
say "STEP 1/5 M4 fitted on the real data"
if [ ! -f out/models/sim/rep_S4_001.rds ]; then
  t0=$(date +%s); "$RS" A18_simulation.R S4 1 > ../logs/log_S4_1.txt 2>&1 || { say "ERROR in the first S4 replicate, see logs/log_S4_1.txt"; exit 1; }
  say "pilot S4 1 done in $(( $(date +%s) - t0 ))s"
fi
seq 1 100 | xargs -P $PAR -n 1 sh -c 'f=out/models/sim/rep_S4_$(printf %03d $0).rds; [ -f "$f" ] && exit 0;
  t0=$(date +%s); "'"$RS"'" A18_simulation.R S4 $0 > ../logs/log_S4_$0.txt 2>&1 || echo "$(date "+%Y-%m-%d %H:%M")  FAILED S4 $0" >> "'"$LOG"'";
  echo "$(date "+%Y-%m-%d %H:%M")  S4 $0 done in $(( $(date +%s) - t0 ))s" >> "'"$LOG"'"'
say "STEP 2/5 main S4 replicates: $(ls out/models/sim/rep_S4_*.rds | wc -l | tr -d ' ') of 100"
"$RS" -e 'for (f in list.files("out/models/sim", "^rep_S4_\\d+\\.rds$", full.names = TRUE)) { x <- readRDS(f)$diag; if (is.null(x$refit)) x$refit <- FALSE
  b <- x[is.finite(x$max_rhat) & x$max_rhat > 1.05 & !x$refit | !is.finite(x$max_rhat), ]; r <- as.integer(sub(".*_(\\d+)\\.rds", "\\1", f))
  for (m in b$model) cat("S4", r, m, "\n") }' 2>/dev/null | while read s r m; do
  say "refit $s $r $m"; "$RS" A18c_sim_refit.R $s $r $m > ../logs/log_refit_${s}_${r}_${m}.txt 2>&1
done
say "STEP 3/5 refits done"
seq 1 100 | xargs -P $PAR -n 1 sh -c 'f=out/models/sim/extra_S4_$(printf %03d $0).rds; [ -f "$f" ] && exit 0; [ -f out/models/sim/rep_S4_$(printf %03d $0).rds ] || exit 0;
  "'"$RS"'" A18d_sim_extra_models.R S4 $0 > ../logs/log_extra_S4_$0.txt 2>&1 || echo "$(date "+%Y-%m-%d %H:%M")  FAILED extra S4 $0" >> "'"$LOG"'";
  echo "$(date "+%Y-%m-%d %H:%M")  extra S4 $0 done" >> "'"$LOG"'"'
say "STEP 4/5 extra models: $(ls out/models/sim/extra_S4_*.rds | wc -l | tr -d ' ') of 100"
"$RS" A18e_sim_summary_all.R > ../final_summary_all_models.txt 2>&1 || { say "ERROR in summary"; exit 1; }
cp out/tables/T15_simulation_all_models.csv out/tables/T15b_simulation_paired_all_models.csv out/tables/S10_simulation_diagnostics_all_models.csv \
   out/tables/S10b_simulation_failures_all_models.csv out/figures/Fig_simulation_all_models.png ../final_summary_all_models.txt ../RESULTS_ALL_MODELS/ 2>/dev/null
say "STEP 5/5 ALL DONE. Results (S1-S4) are in RESULTS_ALL_MODELS; the S1-S3 version is kept in RESULTS_S1_S3_backup."
