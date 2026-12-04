# ADNP

## Overview

We tested whether rare variants (MAF <= 0.01) in *ADNP* are associated with Parkinson's disease (PD) and progressive supranuclear palsy (PSP), in all participants and separately in males and females. Variants were annotated with VEP and grouped into five sets: non-synonymous (excluding loss-of-function), CADD PHRED >= 20, loss-of-function, zinc finger domain (IPR045762) and homeodomain (IPR001356). Each set was tested with SKAT-O adjusted for age, sex (combined analysis only) and PC1-PC10, in GP2 Release 12 (European ancestry, WGS), AMP-PD and the UK Biobank (UKBB, with and without proxy cases). PD results were combined with MetaSKAT, and P values were corrected with Benjamini-Hochberg FDR. Per-variant odds ratios and sex-stratified Fisher exact tests were computed for each cohort.

### Data Statement

- **GP2:** release 12 (https://doi.org/10.5281/zenodo.20932193), European-ancestry WGS, analysed on the GP2 Workbench. Access by application (https://gp2.org); data requests go through AMP PD (https://amp-pd.org).
- **AMP-PD:** release 4.2, controlled access through the AMP PD Knowledge Platform (https://www.amp-pd.org).
- **UK Biobank:** application 45551, controlled access (https://www.ukbiobank.ac.uk).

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

## Software

| Software | Version(s) | Resource URL | RRID |
|---|---|---|---|
| Python (pandas, NumPy, SciPy, statsmodels, openpyxl) | 3 | http://www.python.org/ | RRID:SCR_008394 |
| R | 3.5.2 (cluster), 4.5.0 (GP2 Workbench) | http://www.r-project.org/ | RRID:SCR_001905 |
| SKAT (SKAT-O) | 2.2.3 | https://www.hsph.harvard.edu/skat/ | RRID:SCR_009396 |
| MetaSKAT | 0.80 | http://www.hsph.harvard.edu/skat/metaskat/ | RRID:SCR_003489 |
| PLINK | 1.9 and 2.0 | http://www.nitrc.org/projects/plink | RRID:SCR_001757 |
| BCFtools | 1.16 | https://www.htslib.org/ | RRID:SCR_005227 |
| Ensembl VEP | 114.2 (cluster), 116.0 (GP2 Workbench) | https://www.ensembl.org/info/docs/tools/vep/index.html | RRID:SCR_007931 |
| CADD | 1.7 | https://cadd.gs.washington.edu/ | RRID:SCR_018393 |
| ClinVar | 2024-04-07 (cluster) | https://www.ncbi.nlm.nih.gov/clinvar/ | RRID:SCR_006169 |
| gnomAD | v4.1 (genomes) | https://gnomad.broadinstitute.org/ | RRID:SCR_014964 |
