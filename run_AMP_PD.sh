#!/bin/bash
# ==============================================================================
# run_AMP_PD.sh  -  ADNP rare-variant analysis in AMP-PD (cluster)
#
# Steps
#   1. ADNP rare-variant file (MAF <= 0.01), split by sex
#   2. VEP annotation and SetID file
#   3. SKAT-O and Burden tests (+ meta files for MetaSKAT)
#   4. Per-variant counts (used later by run_variant_level.sh)
#
# Input genotypes were already quality controlled.
# ==============================================================================
set -e

# ------------------------------------------------------------------------------
# Settings
# ------------------------------------------------------------------------------
SCRIPTS=$(dirname "$(readlink -f "$0")")
RESOURCES=$SCRIPTS

WORK=/path/to/working_dir   # shared with run_UKBB.sh
AMP_BFILE=/path/to/AMP_PD_genotypes                                      # QC'd AMP-PD genotypes

# ADNP (MANE transcript ENST00000621696.5, GRCh38)
CHR=20
FROM_BP=50888917
TO_BP=50931437

# Covariate files (in $WORK): covar_AMP_PD.txt, sex_AMP_PD.txt
# Tools needed: plink 1.9, R with SKAT and MetaSKAT

cd $WORK
mkdir -p SKAT annotation

# ------------------------------------------------------------------------------
# 1. ADNP rare-variant file, split by sex
# ------------------------------------------------------------------------------
plink --bfile $AMP_BFILE \
      --chr $CHR --from-bp $FROM_BP --to-bp $TO_BP \
      --keep covar_AMP_PD.txt \
      --update-sex sex_AMP_PD.txt \
      --pheno covar_AMP_PD.txt --pheno-name Status \
      --max-maf 0.01 \
      --make-bed --out SKAT/AMP_PD_ADNP

plink --bfile SKAT/AMP_PD_ADNP --filter-males   --make-bed --out SKAT/AMP_PD_ADNP_Male
plink --bfile SKAT/AMP_PD_ADNP --filter-females --make-bed --out SKAT/AMP_PD_ADNP_Female

# ------------------------------------------------------------------------------
# 2. VEP annotation (VEP 114.2, GENCODE 48) and SetID file
# ------------------------------------------------------------------------------
plink --bfile SKAT/AMP_PD_ADNP --recode vcf bgz --out AMP_PD_ADNP
zcat AMP_PD_ADNP.vcf.gz | awk 'BEGIN{OFS="\t"} /^#CHROM/ || !/^#/ {print $1, $2, $3, $4, $5}' > AMP_PD_vep_input.vcf
bash $SCRIPTS/2_VEP114_annotation.sh AMP_PD        # writes AMP_PD.VEPannotated

python3 $SCRIPTS/2_setid_prep_with_domains.py \
        AMP_PD.VEPannotated \
        $RESOURCES/ADNP.GRCh38.bed \
        $RESOURCES/ADNP_domains.csv \
        SKAT/AMP_PD_ADNP.SETID

# ------------------------------------------------------------------------------
# 3. SKAT-O and Burden tests (age, sex, PC1-PC10; combined and by sex)
# ------------------------------------------------------------------------------
module load nixpkgs/16.09 gcc/7.3 r/3.5.2
srun --mem=160G --cpus-per-task=10 --time=02:00:00 \
     Rscript $SCRIPTS/3_SKAT_AMP_PD.R 2>&1 | tee SKAT_AMP_PD.log

# ------------------------------------------------------------------------------
# 4. Per-variant counts and Fisher tests (combined and by sex)
# ------------------------------------------------------------------------------
for GROUP in Combined Male Female; do
  if [ $GROUP == Combined ]; then BFILE=SKAT/AMP_PD_ADNP; else BFILE=SKAT/AMP_PD_ADNP_$GROUP; fi

  plink --bfile $BFILE --assoc fisher --counts --freq --out annotation/AMP_PD_$GROUP     --output-chr M
  plink --bfile $BFILE --assoc fisher                 --out annotation/AMP_PD_${GROUP}_MAF --output-chr M
done

echo "AMP-PD done."
