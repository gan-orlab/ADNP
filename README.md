# ADNP
Rare-variant and sex-stratified analysis of ADNP in Parkinson's disease and progressive supranuclear palsy (GP2, AMP-PD, UK Biobank): SKAT-O, MetaSKAT, and variant-level analyses.

## Overview

We tested whether rare variants (MAF <= 0.01) in *ADNP* are associated with Parkinson's disease (PD) and progressive supranuclear palsy (PSP), in all participants and separately in males and females. Variants were annotated with VEP and grouped into five sets: non-synonymous (excluding loss-of-function), CADD PHRED >= 20, loss-of-function, zinc finger domain (IPR045762) and homeodomain (IPR001356). Each set was tested with SKAT-O adjusted for age, sex (combined analysis only) and PC1-PC10, in GP2 Release 12 (European ancestry, WGS), AMP-PD and the UK Biobank (UKBB, with and without proxy cases). PD results were combined with MetaSKAT, and P values were corrected with Benjamini-Hochberg FDR. Per-variant odds ratios and sex-stratified Fisher exact tests were computed for each cohort.

## Repository structure

```
ADNP/
|-- README.md
|-- run_GP2.sh                    # GP2 PD and PSP pipeline (GP2 Workbench)
|-- run_AMP_PD.sh                 # AMP-PD pipeline
|-- run_UKBB.sh                   # UKBB pipeline, with and without proxy cases
|-- run_MetaSKAT.sh               # Meta-analyses and FDR correction
|-- run_variant_level.sh          # Per-variant odds ratios, all cohorts
|-- 1_GP2_PD_covariates.py        # GP2 PD covariate file
|-- 1_GP2_PSP_covariates.py       # GP2 PSP covariate file
|-- 2_VEP114_annotation.sh        # VEP annotation
|-- 2_setid_prep_with_domains.py  # SKAT SetID file (gene- and domain-level sets)
|-- 3_SKAT_GP2_PD.R               # SKAT-O, GP2 PD
|-- 3_SKAT_GP2_PSP.R              # SKAT-O, GP2 PSP
|-- 3_SKAT_AMP_PD.R               # SKAT-O, AMP-PD
|-- 3_SKAT_UKBB.R                 # SKAT-O, UKBB
|-- 4_MetaSKAT.R                  # MetaSKAT, Meta-Analysis 1 and 2
|-- 4_variant_level_OR.py         # Per-variant odds ratios and Fisher tests
`-- 5_FDR_correction.R            # Benjamini-Hochberg FDR
```


