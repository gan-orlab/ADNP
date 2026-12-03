#!/bin/bash
# ==============================================================================
# run_variant_level.sh  -  Per-variant odds ratios for all cohorts
#
# Run after the cohort pipelines, in a folder that contains:
#   annotation/           per-variant counts from run_UKBB.sh, run_AMP_PD.sh, run_GP2.sh
#   UKBB.VEPannotated     AMP_PD.VEPannotated
#   GP2_PD.VEPannotated   GP2_PSP.VEPannotated
#
# Output: one <cohort>.VEPannotated.OR.xlsx per cohort
# ==============================================================================
set -e

SCRIPTS=$(dirname "$(readlink -f "$0")")
RESOURCES=$SCRIPTS

# The OR script reads the gene and domain files from the current folder
cp $RESOURCES/ADNP.GRCh38.bed .
cp $RESOURCES/ADNP_domains.csv .

python3 $SCRIPTS/4_variant_level_OR.py AMP_PD     AMP_PD.VEPannotated  annotation
python3 $SCRIPTS/4_variant_level_OR.py UKBB_Small UKBB.VEPannotated    annotation
python3 $SCRIPTS/4_variant_level_OR.py UKBB_Proxy UKBB.VEPannotated    annotation
python3 $SCRIPTS/4_variant_level_OR.py GP2_PD     GP2_PD.VEPannotated  annotation
python3 $SCRIPTS/4_variant_level_OR.py GP2_PSP    GP2_PSP.VEPannotated annotation

echo "Variant-level analysis done."
