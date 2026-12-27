#!/bin/bash
# Prespecified refits for the 7 S4 fits that exceeded R-hat 1.05 (the automatic refit step in run_s4.sh found none).
cd "$(dirname "$0")"; ROOT="$PWD"; LOG="$ROOT/progress_s4.log"
say() { echo "$(date '+%Y-%m-%d %H:%M')  $*" | tee -a "$LOG"; }
RS=$(command -v Rscript || echo /Library/Frameworks/R.framework/Resources/bin/Rscript)
export LC_ALL=en_US.UTF-8 R_LIBS_USER="$ROOT/rlib" R_LIBS="$ROOT/rlib" ITER=1000
cd analysis
for job in "50 M2_cadi" "51 M2_cadi" "52 M2_dep" "53 M2_cadi" "59 M2_cadi" "82 M2_cadi" "95 M2_cadi"; do
  set -- $job; say "refit S4 $1 $2"
  "$RS" A18c_sim_refit.R S4 $1 $2 > ../logs/log_refit_S4_$1_$2.txt 2>&1 || say "refit FAILED S4 $1 $2"
done
"$RS" A18e_sim_summary_all.R > ../final_summary_all_models.txt 2>&1 || { say "ERROR in summary"; exit 1; }
cp out/tables/T15_simulation_all_models.csv out/tables/T15b_simulation_paired_all_models.csv out/tables/S10_simulation_diagnostics_all_models.csv \
   out/tables/S10b_simulation_failures_all_models.csv out/figures/Fig_simulation_all_models.png ../final_summary_all_models.txt ../RESULTS_ALL_MODELS/ 2>/dev/null
say "S4 REFITS DONE"
