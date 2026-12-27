#!/bin/bash
# 100-replicate simulation for the joint SAE model (Israt Jahan, BDHS 2022). Resumable: rerun to continue.
cd "$(dirname "$0")"; ROOT="$PWD"; LOG="$ROOT/progress.log"
say() { echo "$(date '+%Y-%m-%d %H:%M')  $*" | tee -a "$LOG"; }
RS=$(command -v Rscript || echo /Library/Frameworks/R.framework/Resources/bin/Rscript)
[ -x "$RS" ] || { say "ERROR: Rscript not found. Install R from https://cloud.r-project.org"; exit 1; }
export LC_ALL=en_US.UTF-8 R_LIBS_USER="$ROOT/rlib" R_LIBS="$ROOT/rlib" ITER=1000
mkdir -p rlib
NC=$(sysctl -n hw.ncpu 2>/dev/null || nproc); PAR=$(( NC / 2 )); [ $PAR -lt 1 ] && PAR=1
say "START  R: $("$RS" --version 2>&1 | head -1)  cores: $NC  parallel replicates: $PAR"
xcode-select -p >/dev/null 2>&1 || { say "ERROR: Apple command line tools missing. Run: xcode-select --install  then run this again."; exit 1; }
# 1. data from the existing pipeline folder
if [ ! -d data/clean ]; then mkdir -p data; cp -R ../R_pipeline/data/clean data/clean; cp -R ../R_pipeline/data/raw data/raw; fi
say "STEP 1/6 data ready"
# 2. packages
cd analysis
"$RS" install_packages.R > ../log_packages.txt 2>&1 || { say "ERROR: package installation failed, see log_packages.txt"; exit 1; }
say "STEP 2/6 packages ready"
# 3. model inputs
for s in A02_descriptives A03_determinants A05_direct A07_graph A08_model_data A08b_target_population; do
  "$RS" $s.R > ../log_$s.txt 2>&1 || { say "ERROR in $s, see log_$s.txt"; exit 1; }
done
"$RS" precompile.R > ../log_precompile.txt 2>&1 || { say "ERROR compiling Stan, see log_precompile.txt"; exit 1; }
say "STEP 3/6 model inputs ready"
# 4. main fits that define the true parameters (same settings as the thesis: 4 chains, 4000 iterations)
for m in M5 M5sep; do
  [ -f out/models/fit_${m}_main.rds ] || ( ITER=4000 "$RS" A09_fit.R $m > ../log_fit_$m.txt 2>&1 ) &
done; wait
[ -f out/models/fit_M5_main.rds ] && [ -f out/models/fit_M5sep_main.rds ] || { say "ERROR: main fits failed, see log_fit_*.txt"; exit 1; }
say "STEP 4/6 main M5 and M5-sep fits ready"
# 5. replicates 1-100 for S1, S2, S3 (one replicate number at a time across scenarios)
mkdir -p out/models/sim ../logs
for r in $(seq 1 100); do for s in S1 S2 S3; do echo "$s $r"; done; done | \
xargs -P $PAR -n 2 sh -c 'f=out/models/sim/rep_$0_$(printf %03d $1).rds; [ -f "$f" ] && exit 0;
  t0=$(date +%s); "'"$RS"'" A18_simulation.R $0 $1 > ../logs/log_$0_$1.txt 2>&1;
  echo "$(date "+%Y-%m-%d %H:%M")  replicate $0 $1 done in $(( $(date +%s) - t0 ))s" >> "'"$LOG"'"'
n=$(ls out/models/sim/rep_S*_*.rds 2>/dev/null | wc -l | tr -d ' ')
say "STEP 5/6 replicates finished: $n of 300"
# 6. pre-specified refits of non-converged fits, then the summary tables and figure
"$RS" A18b_sim_summary.R > /dev/null 2>&1
awk -F, 'NR>1 && $2>1.05 && $5!="TRUE"{gsub(/"/,""); print $6, $7, $1}' out/tables/S9_simulation_diagnostics.csv | while read s r m; do
  say "refit $s $r $m"; "$RS" A18c_sim_refit.R $s $r $m > ../logs/log_refit_${s}_${r}_${m}.txt 2>&1
done
"$RS" A18b_sim_summary.R > ../final_summary.txt 2>&1
mkdir -p ../RESULTS; cp out/tables/T14_simulation.csv out/tables/T14b_simulation_paired.csv out/tables/S9_simulation_diagnostics.csv out/tables/S9b_simulation_failures.csv out/figures/Fig_simulation.png ../RESULTS/ 2>/dev/null
say "STEP 6/6 ALL DONE. Results are in the RESULTS folder."
