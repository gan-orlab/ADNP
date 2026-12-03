#!/bin/bash
# ==============================================================================
# run_UKBB.sh  -  ADNP rare-variant analysis in the UK Biobank (cluster)
#
# Two designs:  without proxies (PD cases + 1:10 random controls)
#               with proxies    (PD cases + proxy cases + all controls)
#
# Steps
#   1. Genotype QC on the ADNP region of chr20
#   2. Convert to PLINK and remove variants with >5% missingness
#   3. ADNP rare-variant files (MAF <= 0.01) for each design, split by sex
#   4. VEP annotation and SetID file
#   5. SKAT-O and Burden tests (+ meta files for MetaSKAT)
#   6. Per-variant counts (used later by run_variant_level.sh)
# ==============================================================================
set -e

# ------------------------------------------------------------------------------
# Settings
# ------------------------------------------------------------------------------
SCRIPTS=$(dirname "$(readlink -f "$0")")
RESOURCES=$SCRIPTS

WORK=/path/to/working_dir   # shared with run_AMP_PD.sh
UKBB_VCF=/path/to/UKBB_chr20.vcf.gz                                     # UKBB WGS, chr20
UKBB_QC_SAMPLES=/path/to/ukbb_qc_samples.txt                            # unrelated European samples

# ADNP (MANE transcript ENST00000621696.5, GRCh38)
ADNP_REGION=chr20:50888918-50931437

# Covariate files (in $WORK): covar_UKBB.txt (without proxies),
# covar_UKBB_large_withprox.txt (with proxies), sex_UKBB.txt
# Tools needed: bcftools 1.16, plink 1.9, plink2, R with SKAT and MetaSKAT

cd $WORK
mkdir -p SKAT annotation

# ------------------------------------------------------------------------------
# 1. Genotype QC on the ADNP region
#    - keep QC samples and the ADNP region
#    - set genotypes with DP < 25 or GQ < 25 to missing
#    - split multiallelic sites
#    (originally run on the UKB Research Analysis Platform)
# ------------------------------------------------------------------------------
bcftools view --samples-file $UKBB_QC_SAMPLES --force-samples \
              --regions $ADNP_REGION \
              -Oz -o UKBB_ADNP.subset.vcf.gz $UKBB_VCF

bcftools +setGT UKBB_ADNP.subset.vcf.gz -Ou -- -t q -n "." -i 'FMT/DP<25' \
  | bcftools +setGT - -Ou -- -t q -n "." -i 'FMT/GQ<25' \
  | bcftools view -Oz -o UKBB_ADNP.DP25.GQ25.vcf.gz

bcftools norm -m -both -Oz -o UKBB_ADNP.DP25.GQ25.split.vcf.gz UKBB_ADNP.DP25.GQ25.vcf.gz

# ------------------------------------------------------------------------------
# 2. Convert to PLINK, remove variants with >5% missingness,
#    and name variants chr:pos:ref:alt
# ------------------------------------------------------------------------------
plink2 --vcf UKBB_ADNP.DP25.GQ25.split.vcf.gz \
       --double-id \
       --vcf-half-call m \
       --geno 0.05 \
       --set-all-var-ids 'chr@:#:$r:$a' \
       --make-pgen \
       --out UKBB_ADNP_QC

# ------------------------------------------------------------------------------
# 3. ADNP rare-variant files for each design, split by sex
# ------------------------------------------------------------------------------

# Without proxies
plink2 --pfile UKBB_ADNP_QC \
       --keep covar_UKBB.txt \
       --pheno covar_UKBB.txt --pheno-name Status \
       --update-sex sex_UKBB.txt \
       --max-maf 0.01 \
       --make-bed --out SKAT/UKBB_ADNP_small

plink2 --bfile SKAT/UKBB_ADNP_small --keep-males   --make-bed --out SKAT/UKBB_ADNP_small_Male
plink2 --bfile SKAT/UKBB_ADNP_small --keep-females --make-bed --out SKAT/UKBB_ADNP_small_Female

# With proxies
plink2 --pfile UKBB_ADNP_QC \
       --keep covar_UKBB_large_withprox.txt \
       --pheno covar_UKBB_large_withprox.txt --pheno-name Status \
       --update-sex sex_UKBB.txt \
       --max-maf 0.01 \
       --make-bed --out SKAT/UKBB_ADNP_proxy

plink2 --bfile SKAT/UKBB_ADNP_proxy --keep-males   --make-bed --out SKAT/UKBB_ADNP_proxy_Male
plink2 --bfile SKAT/UKBB_ADNP_proxy --keep-females --make-bed --out SKAT/UKBB_ADNP_proxy_Female

# ------------------------------------------------------------------------------
# 4. VEP annotation (VEP 114.2, GENCODE 48) and SetID file
# ------------------------------------------------------------------------------
awk 'BEGIN{OFS="\t"} !/^##/ {print $1, $2, $3, $4, $5}' UKBB_ADNP_QC.pvar > UKBB_vep_input.vcf
bash $SCRIPTS/2_VEP114_annotation.sh UKBB          # writes UKBB.VEPannotated

python3 $SCRIPTS/2_setid_prep_with_domains.py \
        UKBB.VEPannotated \
        $RESOURCES/ADNP.GRCh38.bed \
        $RESOURCES/ADNP_domains.csv \
        SKAT/UKBB_ADNP.SETID

# ------------------------------------------------------------------------------
# 5. SKAT-O and Burden tests (age, sex, PC1-PC10; combined and by sex)
# ------------------------------------------------------------------------------
module load nixpkgs/16.09 gcc/7.3 r/3.5.2
srun --mem=160G --cpus-per-task=10 --time=02:00:00 \
     Rscript $SCRIPTS/3_SKAT_UKBB.R 2>&1 | tee SKAT_UKBB.log

# ------------------------------------------------------------------------------
# 6. Per-variant counts and Fisher tests (combined and by sex)
# ------------------------------------------------------------------------------
for DESIGN in small proxy; do
  if [ $DESIGN == small ]; then LABEL=UKBB_Small; else LABEL=UKBB_Proxy; fi

  for GROUP in Combined Male Female; do
    if [ $GROUP == Combined ]; then BFILE=SKAT/UKBB_ADNP_$DESIGN; else BFILE=SKAT/UKBB_ADNP_${DESIGN}_$GROUP; fi

    plink --bfile $BFILE --assoc fisher --counts --freq --out annotation/${LABEL}_$GROUP     --output-chr M
    plink --bfile $BFILE --assoc fisher                 --out annotation/${LABEL}_${GROUP}_MAF --output-chr M
  done
done

echo "UKBB done."
