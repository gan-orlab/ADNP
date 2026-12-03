#!/bin/bash
# ==============================================================================
# run_GP2.sh  -  ADNP rare-variant analysis in GP2 Release 12, EUR (GP2 Workbench)
#
# Part A: Parkinson's disease (PD)
# Part B: Progressive supranuclear palsy (PSP)
#
# Steps (each part)
#   1. Covariate file (age, sex, PC1-PC10; unrelated European samples)
#   2. ADNP rare-variant file (MAF <= 0.01), split by sex
#   3. VEP annotation and SetID file
#   4. SKAT-O and Burden tests (+ meta files for MetaSKAT, PD only)
#   5. FDR correction
#   6. Per-variant counts (used later by run_variant_level.sh)
# ==============================================================================
set -e

# ------------------------------------------------------------------------------
# Settings
# ------------------------------------------------------------------------------
SCRIPTS=$(dirname "$(readlink -f "$0")")
RESOURCES=$SCRIPTS

GP2_PFILE=/config/workspace/gp2_tier2_eu_release12/wgs/dragen_joint_calling/plink/EUR/chr20_EUR_release12
WORK_PD=/config/2026APR_ADNP_SEX
WORK_PSP=/config/2026APR_ADNP_SEX_PSP

# ADNP (MANE transcript ENST00000621696.5, GRCh38)
CHR=20
FROM_BP=50888917
TO_BP=50931437

# VEP 116.0 (GENCODE 50)
VEP_DATA=$HOME/vep_data
VEP_FASTA=$VEP_DATA/homo_sapiens/116_GRCh38/Homo_sapiens.GRCh38.dna.toplevel.fa.gz
VEP_CLINVAR="$VEP_DATA/clinvar.vcf.gz,ClinVar,vcf,exact,0,ALLELEID,CLNDN,CLNREVSTAT,CLNSIG,CLNSIGCONF"
VEP_CADD="CADD,$VEP_DATA/Plugins/CADD/whole_genome_SNVs.tsv.gz,$VEP_DATA/Plugins/CADD/gnomad.genomes.r4.0.indel.tsv.gz"

# Tools needed: plink 1.9, plink2, python3, conda environments vep_env (VEP) and r_env (SKAT)


################################################################################
# PART A: PARKINSON'S DISEASE
################################################################################
mkdir -p $WORK_PD/SKAT $WORK_PD/annotation
cd $WORK_PD

# A1. Covariate file -> /config/covar/covar_EUR.txt
python3 $SCRIPTS/1_GP2_PD_covariates.py

# A2. ADNP rare-variant file, split by sex
plink2 --pfile $GP2_PFILE \
       --chr $CHR --from-bp $FROM_BP --to-bp $TO_BP \
       --keep /config/covar/covar_EUR.txt \
       --pheno /config/covar/covar_EUR.txt --pheno-name Status \
       --max-maf 0.01 \
       --make-bed --out SKAT/GP2_EUR_ADNP

plink2 --bfile SKAT/GP2_EUR_ADNP --keep-males   --make-bed --out SKAT/GP2_EUR_ADNP_Male
plink2 --bfile SKAT/GP2_EUR_ADNP --keep-females --make-bed --out SKAT/GP2_EUR_ADNP_Female

# A3. VEP annotation and SetID file
plink2 --bfile SKAT/GP2_EUR_ADNP --export vcf bgz --out GP2_PD_vep_input

conda run -n vep_env vep \
      -i GP2_PD_vep_input.vcf.gz -o GP2_PD.VEPannotated \
      --offline --cache --dir $VEP_DATA --fasta $VEP_FASTA --assembly GRCh38 \
      --format vcf --pick_allele --show_ref_allele --af_gnomadg --hgvs --symbol --xref_refseq \
      --custom $VEP_CLINVAR \
      --dir_plugins $VEP_DATA/Plugins --plugin $VEP_CADD \
      --buffer_size 5000 --safe --force_overwrite

python3 $SCRIPTS/2_setid_prep_with_domains.py \
        GP2_PD.VEPannotated \
        $RESOURCES/ADNP.GRCh38.bed \
        $RESOURCES/ADNP_domains.csv \
        SKAT/GP2_EUR.SETID

# A4. SKAT-O and Burden tests (age, sex, PC1-PC10; combined and by sex)
conda run -n r_env Rscript $SCRIPTS/3_SKAT_GP2_PD.R /config/covar/covar_EUR.txt 2>&1 | tee SKAT_GP2_PD.log

# A5. FDR correction
conda run -n r_env Rscript $SCRIPTS/5_FDR_correction.R PD FDR_GP2_PD.tsv SKAT_RESULTS

# A6. Per-variant counts and Fisher tests (combined and by sex)
for GROUP in Combined Male Female; do
  if [ $GROUP == Combined ]; then BFILE=SKAT/GP2_EUR_ADNP; else BFILE=SKAT/GP2_EUR_ADNP_$GROUP; fi

  plink --bfile $BFILE --assoc fisher --counts --freq --out annotation/GP2_PD_$GROUP     --output-chr M
  plink --bfile $BFILE --assoc fisher                 --out annotation/GP2_PD_${GROUP}_MAF --output-chr M
done


################################################################################
# PART B: PROGRESSIVE SUPRANUCLEAR PALSY
################################################################################
mkdir -p $WORK_PSP/SKAT $WORK_PSP/annotation
cd $WORK_PSP

# B1. Covariate file -> /config/covar/covar_EUR_PSP.txt
python3 $SCRIPTS/1_GP2_PSP_covariates.py

# B2. ADNP rare-variant file, split by sex
plink2 --pfile $GP2_PFILE \
       --chr $CHR --from-bp $FROM_BP --to-bp $TO_BP \
       --keep /config/covar/covar_EUR_PSP.txt \
       --pheno /config/covar/covar_EUR_PSP.txt --pheno-name Status \
       --max-maf 0.01 \
       --make-bed --out SKAT/GP2_EUR_ADNP

plink2 --bfile SKAT/GP2_EUR_ADNP --keep-males   --make-bed --out SKAT/GP2_EUR_ADNP_Male
plink2 --bfile SKAT/GP2_EUR_ADNP --keep-females --make-bed --out SKAT/GP2_EUR_ADNP_Female

# B3. VEP annotation and SetID file
plink2 --bfile SKAT/GP2_EUR_ADNP --export vcf bgz --out GP2_PSP_vep_input

conda run -n vep_env vep \
      -i GP2_PSP_vep_input.vcf.gz -o GP2_PSP.VEPannotated \
      --offline --cache --dir $VEP_DATA --fasta $VEP_FASTA --assembly GRCh38 \
      --format vcf --pick_allele --show_ref_allele --af_gnomadg --hgvs --symbol --xref_refseq \
      --custom $VEP_CLINVAR \
      --dir_plugins $VEP_DATA/Plugins --plugin $VEP_CADD \
      --buffer_size 5000 --safe --force_overwrite

python3 $SCRIPTS/2_setid_prep_with_domains.py \
        GP2_PSP.VEPannotated \
        $RESOURCES/ADNP.GRCh38.bed \
        $RESOURCES/ADNP_domains.csv \
        SKAT/GP2_EUR.SETID

# B4. SKAT-O and Burden tests (age, sex, PC1-PC10; combined and by sex)
conda run -n r_env Rscript $SCRIPTS/3_SKAT_GP2_PSP.R /config/covar/covar_EUR_PSP.txt 2>&1 | tee SKAT_GP2_PSP.log

# B5. FDR correction
conda run -n r_env Rscript $SCRIPTS/5_FDR_correction.R PSP FDR_GP2_PSP.tsv SKAT_RESULTS

# B6. Per-variant counts and Fisher tests (combined and by sex)
for GROUP in Combined Male Female; do
  if [ $GROUP == Combined ]; then BFILE=SKAT/GP2_EUR_ADNP; else BFILE=SKAT/GP2_EUR_ADNP_$GROUP; fi

  plink --bfile $BFILE --assoc fisher --counts --freq --out annotation/GP2_PSP_$GROUP     --output-chr M
  plink --bfile $BFILE --assoc fisher                 --out annotation/GP2_PSP_${GROUP}_MAF --output-chr M
done


################################################################################
# Summary-level files to bring to the cluster
#   MetaSKAT:       $WORK_PD/SKAT_RESULTS/GP2_EUR_ADNP*.mat and *.MInfo
#   Variant level:  GP2_PD.VEPannotated, GP2_PSP.VEPannotated, annotation/ files
################################################################################
echo "GP2 done."
