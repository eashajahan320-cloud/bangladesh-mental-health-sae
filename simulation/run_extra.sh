#!/bin/bash
# Extra comparison models (M1, M3, M4) for the 100-replicate simulation. Run AFTER run_sim100.sh has finished.
# Resumable: rerun the same command to continue (finished replicates are kept). Original results are not changed.
cd "$(dirname "$0")"; ROOT="$PWD"; LOG="$ROOT/progress_extra.log"
say() { echo "$(date '+%Y-%m-%d %H:%M')  $*" | tee -a "$LOG"; }
RS=$(command -v Rscript || echo /Library/Frameworks/R.framework/Resources/bin/Rscript)
export LC_ALL=en_US.UTF-8 R_LIBS_USER="$ROOT/rlib" R_LIBS="$ROOT/rlib" ITER=1000
NC=$(sysctl -n hw.ncpu 2>/dev/null || nproc); PAR=$(( NC / 2 )); [ $PAR -lt 1 ] && PAR=1
n0=$(ls analysis/out/models/sim/rep_S*_*.rds 2>/dev/null | wc -l | tr -d ' ')
[ "$n0" -ge 299 ] || { say "ERROR: the main simulation results were not found (found $n0 replicate files)."; exit 1; }
say "START extra models  cores: $NC  parallel: $PAR  main replicates found: $n0"
cd analysis; mkdir -p ../logs
"$RS" -e 'suppressPackageStartupMessages(library(rstan)); rstan_options(auto_write = TRUE); invisible(stan_model("stan/area_uni.stan", isystem = "stan")); invisible(stan_model("stan/area_biv.stan", isystem = "stan")); cat("ok\n")' > ../logs/log_extra_compile.txt 2>&1 \
  || { say "ERROR compiling Stan, see logs/log_extra_compile.txt"; exit 1; }
say "STEP 1/3 models compiled"
# pilot: one replicate first, so a problem shows up in minutes, not hours
if [ ! -f out/models/sim/extra_S1_001.rds ]; then
  t0=$(date +%s); "$RS" A18d_sim_extra_models.R S1 1 > ../logs/log_extra_S1_1.txt 2>&1 \
    || { say "ERROR in the first replicate, see logs/log_extra_S1_1.txt"; exit 1; }
  say "pilot replicate S1 1 done in $(( $(date +%s) - t0 ))s (same simulated data confirmed)"
fi
for r in $(seq 1 100); do for s in S1 S2 S3; do f=out/models/sim/rep_${s}_$(printf %03d $r).rds; [ -f "$f" ] && echo "$s $r"; done; done | \
xargs -P $PAR -n 2 sh -c 'f=out/models/sim/extra_$0_$(printf %03d $1).rds; [ -f "$f" ] && exit 0;
  t0=$(date +%s); "'"$RS"'" A18d_sim_extra_models.R $0 $1 > ../logs/log_extra_$0_$1.txt 2>&1 || echo "$(date "+%Y-%m-%d %H:%M")  FAILED $0 $1 (see logs/log_extra_$0_$1.txt)" >> "'"$LOG"'";
  echo "$(date "+%Y-%m-%d %H:%M")  extra $0 $1 done in $(( $(date +%s) - t0 ))s" >> "'"$LOG"'"'
n=$(ls out/models/sim/extra_S*_*.rds 2>/dev/null | wc -l | tr -d ' ')
say "STEP 2/3 extra replicates finished: $n of $n0"
"$RS" A18e_sim_summary_all.R > ../final_summary_all_models.txt 2>&1 || { say "ERROR in summary, see final_summary_all_models.txt"; exit 1; }
mkdir -p ../RESULTS_ALL_MODELS
cp out/tables/T15_simulation_all_models.csv out/tables/T15b_simulation_paired_all_models.csv out/tables/S10_simulation_diagnostics_all_models.csv \
   out/tables/S10b_simulation_failures_all_models.csv out/figures/Fig_simulation_all_models.png ../final_summary_all_models.txt ../RESULTS_ALL_MODELS/ 2>/dev/null
say "STEP 3/3 ALL DONE. Results are in the RESULTS_ALL_MODELS folder."
