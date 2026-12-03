#!/bin/bash
# ==============================================================================
# run_MetaSKAT.sh  -  Meta-analysis of AMP-PD, UKBB and GP2 (cluster)
#
# Run after run_UKBB.sh, run_AMP_PD.sh and run_GP2.sh.
#
# Steps
#   1. Check that all cohort meta files are present
#   2. MetaSKAT
#        Meta-Analysis 1: AMP-PD + UKBB without proxies + GP2
#        Meta-Analysis 2: AMP-PD + UKBB with proxies    + GP2
#   3. FDR correction (AMP-PD, UKBB and both meta-analyses)
# ==============================================================================
set -e

# ------------------------------------------------------------------------------
# Settings
# ------------------------------------------------------------------------------
SCRIPTS=$(dirname "$(readlink -f "$0")")
WORK=/path/to/working_dir   # same as run_UKBB.sh / run_AMP_PD.sh

cd $WORK
mkdir -p METASKAT

# ------------------------------------------------------------------------------
# 1. Check meta files
#    AMP-PD and UKBB: SKAT/   (from run_AMP_PD.sh and run_UKBB.sh)
#    GP2:             METASKAT/ (copied from the GP2 Workbench)
# ------------------------------------------------------------------------------
for GROUP in "" _Male _Female; do
  for FILE in SKAT/AMP_PD_ADNP$GROUP SKAT/UKBB_ADNP_small$GROUP SKAT/UKBB_ADNP_proxy$GROUP METASKAT/GP2_EUR_ADNP$GROUP; do
    if [ ! -f $FILE.mat ] || [ ! -f $FILE.MInfo ]; then
      echo "Missing meta file: $FILE.mat / $FILE.MInfo"
      exit 1
    fi
  done
done

# ------------------------------------------------------------------------------
# 2. MetaSKAT (SKAT-O and Burden; combined and by sex)
# ------------------------------------------------------------------------------
module load nixpkgs/16.09 gcc/7.3 r/3.5.2
srun --mem=160G --cpus-per-task=10 --time=02:00:00 \
     Rscript $SCRIPTS/4_MetaSKAT.R 2>&1 | tee METASKAT.log

# ------------------------------------------------------------------------------
# 3. FDR correction (within each cohort / meta-analysis and test type)
# ------------------------------------------------------------------------------
Rscript $SCRIPTS/5_FDR_correction.R PD FDR_AMP_UKBB_Meta_PD.tsv SKAT METASKAT

echo "MetaSKAT done."
