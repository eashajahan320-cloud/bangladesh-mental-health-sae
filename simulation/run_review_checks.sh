#!/bin/bash
# Review checks on the real data (about 40-60 minutes): three M5 variants in parallel, then the summary.
cd "$(dirname "$0")"; ROOT="$PWD"; LOG="$ROOT/progress_review.log"
say() { echo "$(date '+%Y-%m-%d %H:%M')  $*" | tee -a "$LOG"; }
RS=$(command -v Rscript || echo /Library/Frameworks/R.framework/Resources/bin/Rscript)
export LC_ALL=en_US.UTF-8 R_LIBS_USER="$ROOT/rlib" R_LIBS="$ROOT/rlib"
cd analysis; say "START review checks"
"$RS" A26_review_checks.R fit ppc > ../logs/log_review_ppc.txt 2>&1 || { say "ERROR in first fit, see logs/log_review_ppc.txt"; exit 1; } &
sleep 240
"$RS" A26_review_checks.R fit weighted > ../logs/log_review_weighted.txt 2>&1 &
"$RS" A26_review_checks.R fit specbym2 > ../logs/log_review_specbym2.txt 2>&1 &
wait; say "fits done"
"$RS" A26_review_checks.R summary > ../review_checks_summary.txt 2>&1 || { say "ERROR in summary, see review_checks_summary.txt"; exit 1; }
say "REVIEW CHECKS DONE"
