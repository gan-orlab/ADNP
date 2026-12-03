# -*- coding: utf-8 -*-

import pandas as pd
import numpy as np

from scipy.stats import chi2_contingency
from scipy.stats import fisher_exact
from scipy.stats import norm
from statsmodels.stats.meta_analysis import combine_effects


import sys
cohort_name = sys.argv[1]

"""#Process annotations"""

import os
import pandas as pd

# Working folder
base_path = '.'

# 1. VEP input file
input_vep = os.path.join(base_path, sys.argv[2])

print(f"Loading VEP file from: {input_vep}")


import pandas as pd

# Find the VEP header line
with open(input_vep) as f:
    for i, line in enumerate(f):
        if line.startswith("#Uploaded_variation"):
            cols = line.lstrip("#").rstrip("\n").split("\t")
            header_row = i
            break

# Read the VEP table
VEP_df = pd.read_csv(
    input_vep,
    sep="\t",
    skiprows=header_row + 1,
    names=cols,
    comment="#",
    low_memory=False,
)

# 2. EXPAND EXTRA COLUMN
# Tags without '=' are skipped
extra_df = (
    VEP_df["Extra"]
      .str.split(';')
      .apply(lambda items: dict(s.split('=', 1) for s in items if "=" in s))
      .apply(pd.Series)
)

# Merge and drop the raw Extra column
VEP_df = pd.concat([VEP_df.drop(columns="Extra"), extra_df], axis=1)

# 3. Keep LoF, non-synonymous or CADD >= 20 variants
# Convert CADD to numeric for comparison
VEP_df['CADD_PHRED'] = pd.to_numeric(VEP_df['CADD_PHRED'], errors='coerce')

lof_terms = ['stop_gained', 'frameshift_variant', 'start_lost', 'stop_lost', 'splice_acceptor_variant', 'splice_donor_variant', 'transcript_ablation', 'exon_loss_variant']
nonsyn_terms = ['missense_variant', 'inframe_insertion', 'inframe_deletion', 'stop_retained_variant', 'start_retained_variant', 'protein_altering_variant', 'coding_sequence_variant', 'splice_region_variant']

# Create the masks
mask_lof = VEP_df['Consequence'].str.contains('|'.join(lof_terms), regex=True)
mask_ns = (VEP_df['Consequence'].str.contains('|'.join(nonsyn_terms), regex=True) & ~VEP_df['Consequence'].str.contains('synonymous_variant'))
mask_high_cadd = VEP_df['CADD_PHRED'] >= 20

# Final filtered DataFrame
VEP_df = VEP_df[mask_high_cadd | mask_lof | mask_ns].copy()

VEP_df

VEP_df.info()

# Reformat Functions

def extract0(col):
  parts = str(col).split(':', 1)
  if len(parts) > 1:
    return parts[0]
  else:
    return col

def extract1(col):
  parts = str(col).split(':', 1)
  if len(parts) > 1:
    return parts[1]
  else:
    return col

# Actual Reformat

VEP_df["Chromosome"] = VEP_df['Location'].apply(extract0)
VEP_df["Location"] = VEP_df['Location'].apply(extract1)

VEP_df["HGVSc"] = VEP_df["HGVSc"].apply(extract1)
VEP_df["HGVSp"] = VEP_df["HGVSp"].apply(extract1)

VEP_df["Consequence"] = VEP_df["Consequence"].str.replace("_variant", "")

# Filter & Reorder
cols_req = [
    'SYMBOL','Gene', 'Chromosome', 'Location', 'REF_ALLELE', 'Allele', 'HGVSc', 'HGVSp',
    'Uploaded_variation', 'Consequence',
    'CADD_PHRED', 'am_class', 'am_pathogenicity',
    'ClinVar_CLNSIG', 'gnomADg_AF','gnomADg_ASJ_AF', 'gnomADg_NFE_AF']

for col in cols_req:
    if col not in VEP_df.columns:
        VEP_df[col] = pd.NA

VEP_df = VEP_df[cols_req]

VEP_df

# Rename
header_map = {
    'Uploaded_variation': 'Variant ID',
    'SYMBOL': 'Gene',
    'Gene': 'Ensembl Gene Reference ID',
    'Chromosome': 'Chromosome',
    'Location': 'Position',
    'REF_ALLELE': 'Reference Allele',
    'Allele': 'Alternate Allele',
    'HGVSc': 'cDNA',
    'HGVSp': 'Amino Acid',
    'Consequence': 'Variant Type',
    'CADD_PHRED': 'CADD v1.7 Phred Score',
    'am_class' : 'AlphaMissense Class',
    'am_pathogenicity' : 'AlphaMissense Score',
    'ClinVar': 'Clinical Significance (ClinVar)',
    'gnomADg_AF': 'gnomADg Allele Frequency',
    'gnomADg_ASJ_AF': 'gnomADg AF Ashkenazi',
    'gnomADg_NFE_AF': 'gnomADg AF Non-Finnish European'
}

VEP_df.rename(columns = header_map, inplace=True)
VEP_df

"""#Process freqs & counts, then Merge"""

import pandas as pd
import numpy as np
import os


# Merge PLINK counts and frequencies (Combined)

# 1. Input files
freq_path = os.path.join(base_path, sys.argv[3], f'{cohort_name}_Combined_MAF.assoc.fisher')
counts_path = os.path.join(base_path, sys.argv[3], f'{cohort_name}_Combined.assoc.fisher')

# 2. Read
freq_df = pd.read_csv(freq_path, sep=r'\s+')
counts_df = pd.read_csv(counts_path, sep=r'\s+')

# Format strings
freq_df['SNP'] = freq_df['SNP'].astype(str)
counts_df['SNP'] = counts_df['SNP'].astype(str)
freq_df['A1'] = freq_df['A1'].astype(str)
counts_df['A1'] = counts_df['A1'].astype(str)

# 3. Merge on SNP
# Merge on SNP only initially
merged_temp = pd.merge(
    counts_df[['CHR', 'SNP', 'BP', 'A1', 'A2', 'C_A', 'C_U']],
    freq_df[['SNP', 'A1', 'A2', 'F_A', 'F_U']],
    on='SNP',
    suffixes=('_cnt', '_frq')
)

# 4. FILTER & CORRECT
# Case A: Perfect Match (A1 in counts == A1 in freq)
mask_match = (merged_temp['A1_cnt'] == merged_temp['A1_frq'])

# Case B: Allele Swap (A1 in counts == A2 in freq)
mask_swap = (merged_temp['A1_cnt'] == merged_temp['A2_frq'])

# Keep only valid matches (direct or swapped)
valid_rows = merged_temp[mask_match | mask_swap].copy()

# 5. Assign frequencies

# If swapped: New F_A = Old F_U
valid_rows['final_F_A'] = np.where(mask_match[valid_rows.index], valid_rows['F_A'], valid_rows['F_U'])

# If swapped: New F_U = Old F_A
valid_rows['final_F_U'] = np.where(mask_match[valid_rows.index], valid_rows['F_U'], valid_rows['F_A'])

# 6. CLEANUP
MAF_and_counts_df = valid_rows[['CHR', 'SNP', 'BP', 'A1_cnt', 'A2_cnt', 'C_A', 'C_U', 'final_F_A', 'final_F_U']].copy()

# Rename back to standard headers
MAF_and_counts_df.rename(columns={
    'A1_cnt': 'A1',
    'A2_cnt': 'A2',
    'final_F_A': 'F_A',
    'final_F_U': 'F_U'
}, inplace=True)

print(f"Total Rows Recovered: {len(MAF_and_counts_df)}")
MAF_and_counts_df.head()

# Merge with the VEP annotation

print("Merging PLINK and VEP...")

# 1. ENSURE STRING CONSISTENCY
MAF_and_counts_df['SNP'] = MAF_and_counts_df['SNP'].astype(str).str.strip()
MAF_and_counts_df['A1'] = MAF_and_counts_df['A1'].astype(str).str.strip()

VEP_df['Variant ID'] = VEP_df['Variant ID'].astype(str).str.strip()
VEP_df['Alternate Allele'] = VEP_df['Alternate Allele'].astype(str).str.strip()
# Ensure Reference Allele exists (fill with empty if missing)
if 'Reference Allele' not in VEP_df.columns:
    VEP_df['Reference Allele'] = ''
VEP_df['Reference Allele'] = VEP_df['Reference Allele'].astype(str).str.strip()

# 2. DEFINE GROUPS
# Group A: Custom IDs (Not rsIDs) -> Always Relaxed (ID Only)
mask_custom = ~VEP_df['Variant ID'].str.startswith('rs')
vep_custom = VEP_df[mask_custom].copy()

# Group B & C: rsIDs
vep_rs_all = VEP_df[~mask_custom].copy()

# Identify "Indel" rsIDs (Where Ref OR Alt is '-')
# If either allele is '-', match on rsID only
mask_indel = (vep_rs_all['Reference Allele'] == '-') | (vep_rs_all['Alternate Allele'] == '-')
vep_rs_indel = vep_rs_all[mask_indel].copy()  # Relaxed
vep_rs_strict = vep_rs_all[~mask_indel].copy() # Strict

# PLINK Data Split
plink_rs = MAF_and_counts_df[MAF_and_counts_df['SNP'].str.startswith('rs')]
plink_custom = MAF_and_counts_df[~MAF_and_counts_df['SNP'].str.startswith('rs')]

print(f"Merge groups:")
print(f"  1. SNP rsIDs (Strict Match):   {len(vep_rs_strict)} variants")
print(f"  2. Indel rsIDs (Relaxed ID):   {len(vep_rs_indel)} variants (Ref/Alt was '-')")
print(f"  3. Custom IDs (Relaxed ID):    {len(vep_custom)} variants")

# 3. EXECUTE MERGES

# Merge 1: Strict rsIDs (Match ID + Allele)
merged_rs_strict = pd.merge(
    vep_rs_strict, plink_rs,
    left_on=['Variant ID', 'Alternate Allele'],
    right_on=['SNP', 'A1'],
    how='inner'
)

# Merge 2: Indel rsIDs (Match ID Only)
merged_rs_indel = pd.merge(
    vep_rs_indel, plink_rs,
    left_on='Variant ID',
    right_on='SNP',
    how='inner'
)

# Merge 3: Custom IDs (Match ID Only)
merged_custom = pd.merge(
    vep_custom, plink_custom,
    left_on='Variant ID',
    right_on='SNP',
    how='inner'
)

# 4. COMBINE ALL STREAMS
merged_df = pd.concat([merged_rs_strict, merged_rs_indel, merged_custom], ignore_index=True)

# 5. Sort and remove duplicates
merged_df = merged_df.drop(columns=['CHR', 'SNP', 'BP', 'A1', 'A2'])

# Sort (Chrom -> Position)
def get_chrom_order(val):
    val = str(val).upper().replace('CHR', '').strip()
    if val == 'X': return 23
    if val == 'Y': return 24
    if val in ['M', 'MT']: return 25
    try: return int(val)
    except: return 999

merged_df['temp_sort'] = merged_df['Chromosome'].apply(get_chrom_order)
merged_df = merged_df.sort_values(by=['temp_sort', 'Position'])
merged_df = merged_df.drop(columns=['temp_sort'])

# CHECK FOR DUPLICATES
# The relaxed merge (ID only) can cause duplicates if PLINK has multiple entries for one rsID.
# We drop duplicates based on the VEP variant identity.
initial_count = len(merged_df)
merged_df = merged_df.drop_duplicates(subset=['Variant ID', 'Alternate Allele', 'Gene'])
final_count = len(merged_df)

if initial_count > final_count:
    print(f"Removed {initial_count - final_count} duplicate rows created by relaxed merging.")

print(f"Final merged variants: {len(merged_df)}")

# ==============================================================================
# VEP variants that were not merged
# ==============================================================================
# Re-calculate missing from original VEP input
input_ids = VEP_df['Variant ID'].unique()
merged_ids = merged_df['Variant ID'].unique()
missing_ids = set(input_ids) - set(merged_ids)

if len(missing_ids) > 0:
    print(f"Not merged: {len(missing_ids)} variants.")
    # Show sample of missing
    missing_df = VEP_df[VEP_df['Variant ID'].isin(missing_ids)].head(5)
    print("Sample of remaining missing variants:")
    print(missing_df[['Variant ID', 'Alternate Allele', 'Reference Allele']])
else:
    print("All VEP variants merged.")

merged_df.head()

# Sort by genomic position

print("Sorting variants by Position...")

# 1. Create a temporary sorting key for Chromosomes
# so that chr2 comes before chr10
def get_chrom_order(val):
    val = str(val).upper().replace('CHR', '').strip()
    if val == 'X': return 23
    if val == 'Y': return 24
    if val in ['M', 'MT']: return 25
    try:
        return int(val)
    except:
        return 999  # Put unknown chromosomes at the end

merged_df['chrom_sort_key'] = merged_df['Chromosome'].apply(get_chrom_order)

# 2. Sort by Chromosome (numerically) and then Position
merged_df = merged_df.sort_values(by=['chrom_sort_key', 'Position'])

# 3. Drop the temporary key
merged_df = merged_df.drop(columns=['chrom_sort_key'])

print("Variants sorted by genomic position.")
merged_df.head()

merged_df


"""# Reformat"""

# Rename new col
header_map2 = {
    'C_A': 'N (Case)',
    'C_U': 'N (Control)',
    'F_A': 'MAF (Case)',
    'F_U': 'MAF (Control)'
}

merged_df = merged_df.rename(columns=header_map2)

# Remove variants where both N (Case) and N (Control) are 0


excluded_df = merged_df[(merged_df['N (Case)'] == 0) & (merged_df['N (Control)'] == 0)]
print(f'Number of excluded rows: {len(excluded_df)}')


merged_df = merged_df[~merged_df.index.isin(excluded_df.index)]

# Re-order

last_4_cols = merged_df.columns[-4:]
other_cols = merged_df.columns[:-4]

# Insert the last 4 columns at the 9th position
reordered_cols = list(other_cols[:9]) + list(last_4_cols) + list(other_cols[9:])

# Reorder the DataFrame
ordered_merged_df = merged_df[reordered_cols]

ordered_merged_df.head()

"""#Odds Ratio Calculation

Recheck cohort numbers
"""

cohort_totals = {
    "UKBB_Small": {"cases": 3384, "controls": 33837},
    "UKBB_Proxy": {"cases": 17999, "controls": 338767},
    "AMP_PD": {"cases": 3051, "controls": 3667},
    "GP2_PSP": {"cases": 828, "controls": 2993},
    "GP2_PD": {"cases": 13652, "controls": 2528}
}

def calculate_confidence_interval(a, b, c, d):
    """
    Calculate 95% CI for the Odds Ratio using the normal approximation.
    a = case_count
    b = case_total - case_count
    c = control_count
    d = control_total - control_count
    """
    # Calculate OR
    if a == 0 or b == 0 or c == 0 or d == 0:
        # If any cell is zero, directly return NaNs for CI
        return np.nan, np.nan

    or_val = (a * d) / (b * c)
    # Calculate standard error of ln(OR)
    se = np.sqrt((1/a) + (1/b) + (1/c) + (1/d))
    # CI on log scale
    log_or = np.log(or_val)
    ci_lower = np.exp(log_or - 1.96 * se)
    ci_upper = np.exp(log_or + 1.96 * se)
    return ci_lower, ci_upper

def calculate_p_value_from_or(a, b, c, d):
    """
    Calculate p-value based on the Odds Ratio and its standard error.
    """
    if a == 0 or b == 0 or c == 0 or d == 0:
        return np.nan

    # Calculate Odds Ratio
    or_val = (a * d) / (b * c)

    # Calculate standard error of log(OR)
    se_log_or = np.sqrt((1/a) + (1/b) + (1/c) + (1/d))

    # Calculate z-score
    z = np.log(or_val) / se_log_or

    # Calculate two-tailed p-value
    p_value = 2 * (1 - norm.cdf(abs(z)))
    return p_value

def calculate_odds_ratio_no_adjust(data, cohort_name):
    """
    Calculate Odds Ratios without continuity correction for a specific cohort.
    Use OR-based p-value calculation for consistency with OR and CI.
    """
    case_total = cohort_totals[cohort_name]["cases"]
    control_total = cohort_totals[cohort_name]["controls"]

    odds_ratios = []
    p_values = []
    ci_lowers = []
    ci_uppers = []

    for _, row in data.iterrows():
        case_count = row['N (Case)']
        control_count = row['N (Control)']

        a = case_count
        b = case_total - case_count
        c = control_count
        d = control_total - control_count

        try:
            # Calculate OR
            if a == 0 or b == 0 or c == 0 or d == 0:
                odds_ratio = np.nan
                p = np.nan
                ci_lower, ci_upper = np.nan, np.nan
            else:
                odds_ratio = (a * d) / (b * c)

                # Use OR-based p-value calculation
                p = calculate_p_value_from_or(a, b, c, d)

                # Calculate CI
                ci_lower, ci_upper = calculate_confidence_interval(a, b, c, d)

        except ZeroDivisionError:
            odds_ratio, p = np.nan, np.nan
            ci_lower, ci_upper = np.nan, np.nan

        odds_ratios.append(odds_ratio)
        p_values.append(p)
        ci_lowers.append(ci_lower)
        ci_uppers.append(ci_upper)

    data['OR'] = odds_ratios
    data['P-value'] = p_values
    data['OR 95% CI Lower'] = ci_lowers
    data['OR 95% CI Upper'] = ci_uppers
    return data


def calculate_odds_ratio_ratio_adjusted(data, cohort_name):
    """
    Calculate Odds Ratios with continuity correction (0.5 added to each cell) for a specific cohort.
    Use OR-based p-value calculation for consistency with OR and CI.
    """
    case_total = cohort_totals[cohort_name]["cases"]
    control_total = cohort_totals[cohort_name]["controls"]

    odds_ratios = []
    p_values = []
    ci_lowers = []
    ci_uppers = []

    for _, row in data.iterrows():
        case_count = row['N (Case)']
        control_count = row['N (Control)']

        # Continuity correction: add 0.5 to each cell
        a = case_count + 0.5
        b = (case_total - case_count) + 0.5
        c = control_count + 0.5
        d = (control_total - control_count) + 0.5

        try:
            # Calculate OR
            if a == 0 or b == 0 or c == 0 or d == 0:
                odds_ratio = np.nan
                p = np.nan
                ci_lower, ci_upper = np.nan, np.nan
            else:
                odds_ratio = (a * d) / (b * c)

                # Use OR-based p-value calculation
                p = calculate_p_value_from_or(a, b, c, d)

                # Calculate CI using corrected counts
                ci_lower, ci_upper = calculate_confidence_interval(a, b, c, d)

        except ZeroDivisionError:
            odds_ratio, p = np.nan, np.nan
            ci_lower, ci_upper = np.nan, np.nan

        odds_ratios.append(odds_ratio)
        p_values.append(p)
        ci_lowers.append(ci_lower)
        ci_uppers.append(ci_upper)

    data['OR (Continuity Corrected)'] = odds_ratios
    data['P-value (Continuity Corrected)'] = p_values
    data['OR (Continuity Corrected) 95% CI Lower'] = ci_lowers
    data['OR (Continuity Corrected) 95% CI Upper'] = ci_uppers
    return data

# Calculate corrected and non-corrected ORs and P-values
adjusted_OR_df = calculate_odds_ratio_ratio_adjusted(ordered_merged_df, cohort_name)
final_df = calculate_odds_ratio_no_adjust(adjusted_OR_df, cohort_name)

final_df

"""#Reformat and Save"""


# ==============================================================================
# Add male and female counts and P values
# ==============================================================================
def load_and_merge_stratified(final_ordered_df, cohort_name, tag):
    freq_path = os.path.join(base_path, sys.argv[3], f'{cohort_name}_{tag}_MAF.assoc.fisher')
    counts_path = os.path.join(base_path, sys.argv[3], f'{cohort_name}_{tag}.assoc.fisher')
    
    if not os.path.exists(freq_path) or not os.path.exists(counts_path):
        return final_ordered_df
        
    counts_df = pd.read_csv(counts_path, sep='\s+', dtype={'SNP': str})
    freq_df = pd.read_csv(freq_path, sep='\s+', dtype={'SNP': str})
    
    merged_sub = pd.merge(counts_df, freq_df, on='SNP', how='left')
    
    appended = pd.merge(final_ordered_df, merged_sub[['SNP', 'C_A', 'C_U', 'F_A', 'F_U', 'P_x']], left_on='Variant ID', right_on='SNP', how='left')
    
    appended.rename(columns={'C_A': f'{tag}_N (Case)', 'C_U': f'{tag}_N (Control)', 'F_A': f'{tag}_MAF_Case', 'F_U': f'{tag}_MAF_Control', 'P_x': f'{tag}_P-value'}, inplace=True)
    appended = appended.drop(columns=['SNP'])
    return appended

final_df = load_and_merge_stratified(final_df, cohort_name, "Male")
final_df = load_and_merge_stratified(final_df, cohort_name, "Female")


final_df.info()

# Define reordered column groups
early_cols = [
    'Gene', 'Ensembl Gene Reference ID', 'Chromosome', 'Position',
    'Reference Allele', 'Alternate Allele', 'cDNA', 'Amino Acid',
    'Variant ID', 'Variant Type', 'N (Case)', 'N (Control)', 'MAF (Case)', 'MAF (Control)'
]
for tag in ['Male', 'Female']:
    early_cols += [f'{tag}_N (Case)', f'{tag}_N (Control)', f'{tag}_MAF_Case', f'{tag}_MAF_Control']


# Move uncorrected stats before corrected
stat_cols = [
    'OR', 'P-value', 'OR 95% CI Lower', 'OR 95% CI Upper',
    'OR (Continuity Corrected)', 'P-value (Continuity Corrected)',
    'OR (Continuity Corrected) 95% CI Lower', 'OR (Continuity Corrected) 95% CI Upper'
]
for tag in ['Male', 'Female']:
    stat_cols += [f'{tag}_P-value']


later_cols = [
    'CADD v1.7 Phred Score', 'AlphaMissense Class', 'AlphaMissense Score',
    'ClinVar_CLNSIG', 'gnomADg Allele Frequency',
    'gnomADg AF Ashkenazi', 'gnomADg AF Non-Finnish European'
]

# Combine and apply the new column order
new_col_order = early_cols + stat_cols + later_cols
final_ordered_df = final_df[new_col_order]

if 'UKBB' in cohort_name:
    # remove chr from Chromosome column
    final_ordered_df['Chromosome'] = final_ordered_df['Chromosome'].str.replace('chr', '')

final_ordered_df

# Map variants to the gene and domains
import pandas as pd
import os

# 1. SETUP & LOAD
bed_path = os.path.join(base_path, "ADNP.GRCh38.bed")
domain_path = os.path.join(base_path, "ADNP_domains.csv")

print("--- Loading Annotation Files ---")
genes_bed = pd.read_csv(
    bed_path, sep=r'\s+', header=None,
    names=['chrom', 'start', 'end', 'transcript', 'gene'],
    comment='t', dtype={'chrom': str, 'start': float, 'end': float, 'gene': str}
)
try:
    domains_csv = pd.read_csv(domain_path)
except FileNotFoundError:
    domains_csv = pd.DataFrame(columns=['Chromosome', 'Genomic_Start', 'Genomic_End', 'Domain_Name'])

# 2. Prepare data types
# Clean Variants
final_ordered_df['Chromosome'] = final_ordered_df['Chromosome'].astype(str).str.strip().str.replace('chr', '', case=False)

# VEP ranges (e.g. "15284052-15284053"): keep the start position
def clean_position(val):
    val = str(val).strip()
    # If it's a range like "100-101", take the first number
    if '-' in val:
        return val.split('-')[0]
    return val

final_ordered_df['Position'] = final_ordered_df['Position'].apply(clean_position)

# Convert to numeric
final_ordered_df['Position'] = pd.to_numeric(final_ordered_df['Position'], errors='coerce')
final_ordered_df = final_ordered_df.dropna(subset=['Position'])

# Clean BED
genes_bed['chrom'] = genes_bed['chrom'].astype(str).str.strip().str.replace('chr', '', case=False)
genes_bed['start'] = pd.to_numeric(genes_bed['start'], errors='coerce')
genes_bed['end'] = pd.to_numeric(genes_bed['end'], errors='coerce')

# Clean Domains
domains_csv['Chromosome'] = domains_csv['Chromosome'].astype(str).str.strip().str.replace('chr', '', case=False)
domains_csv['Genomic_Start'] = pd.to_numeric(domains_csv['Genomic_Start'], errors='coerce')
domains_csv['Genomic_End'] = pd.to_numeric(domains_csv['Genomic_End'], errors='coerce')

# 3. Map by position
def apply_mapping(variants_df, annot_df, var_chr, var_pos, ann_chr, ann_start, ann_end, ann_col, new_col_name):
    # 1. Drop existing column if it exists
    if new_col_name in variants_df.columns:
        variants_df = variants_df.drop(columns=[new_col_name])

    # 2. Merge on Chromosome
    merged = pd.merge(
        variants_df,
        annot_df[[ann_chr, ann_start, ann_end, ann_col]],
        left_on=var_chr,
        right_on=ann_chr,
        how='inner'
    )

    # 3. Filter: Keep only where Position is inside [Start, End]
    if 'bed' in str(annot_df.columns).lower() or 'start' in str(annot_df.columns).lower():
         # 0-based exclusive for BED
         mask = (merged[var_pos] > merged[ann_start]) & (merged[var_pos] <= merged[ann_end])
    else:
         # 1-based inclusive for others
         mask = (merged[var_pos] >= merged[ann_start]) & (merged[var_pos] <= merged[ann_end])

    filtered = merged[mask].copy()

    # 4. Rename and Cleanup
    filtered = filtered.rename(columns={ann_col: new_col_name})

    cols_to_drop = [ann_chr, ann_start, ann_end]
    cols_to_drop = [c for c in cols_to_drop if c not in variants_df.columns]
    filtered = filtered.drop(columns=cols_to_drop, errors='ignore')

    # Drop duplicates
    filtered = filtered.drop_duplicates(subset=['Variant ID', new_col_name])

    return filtered

# --- EXECUTE GENE MAPPING ---
print("Mapping Genes...")
gene_df = apply_mapping(
    final_ordered_df, genes_bed,
    var_chr='Chromosome', var_pos='Position',
    ann_chr='chrom', ann_start='start', ann_end='end', ann_col='gene',
    new_col_name='Gene'
)
print(f"Gene-mapped rows: {len(gene_df)}")

# --- EXECUTE DOMAIN MAPPING ---
print("Mapping Domains...")
if not gene_df.empty:
    domain_df = apply_mapping(
        gene_df, domains_csv,
        var_chr='Chromosome', var_pos='Position',
        ann_chr='Chromosome', ann_start='Genomic_Start', ann_end='Genomic_End', ann_col='Domain_Name',
        new_col_name='Domain_Name'
    )
    print(f"Domain-mapped rows: {len(domain_df)}")
else:
    domain_df = pd.DataFrame()
    print("Skipping domains (no genes mapped).")

# --- DISPLAY ---
print("\n--- Gene DF Head ---")
print(gene_df[['Gene', 'Chromosome', 'Position']].head())

# --- 1. REORDER COLUMNS ---

# Reorder Gene DF: Put 'Gene' first
if 'Gene' in gene_df.columns:
    # Create list: ['Gene', ... all other columns ...]
    cols = ['Gene'] + [c for c in gene_df.columns if c != 'Gene']
    gene_df = gene_df[cols]

# Reorder Domain DF: Put 'Gene' and 'Domain_Name' first
if not domain_df.empty and 'Gene' in domain_df.columns and 'Domain_Name' in domain_df.columns:
    # Create list: ['Gene', 'Domain_Name', ... all other columns ...]
    cols = ['Gene', 'Domain_Name'] + [c for c in domain_df.columns if c not in ['Gene', 'Domain_Name']]
    domain_df = domain_df[cols]

# --- 2. SAVE TO EXCEL ---

# Define the output path
output_excel_path = os.path.join(base_path, f'{cohort_name}.VEPannotated.OR.xlsx')

print(f"Saving to: {output_excel_path} ...")

with pd.ExcelWriter(output_excel_path, engine='openpyxl') as writer:
    # Sheet 1: Gene Level Data
    gene_df.to_excel(writer, sheet_name='Gene Level', index=False)

    # Sheet 2: Domain Level Data
    if not domain_df.empty:
        domain_df.to_excel(writer, sheet_name='Domain Level', index=False)
    else:
        # Create empty sheet with headers if no domains found
        pd.DataFrame(columns=gene_df.columns).to_excel(writer, sheet_name='Domain Level', index=False)

print("File saved.")