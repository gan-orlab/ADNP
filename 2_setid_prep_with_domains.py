#!/usr/bin/env python3
# ==============================================================================
# 2_setid_prep_with_domains.py
# Builds the SKAT SetID file for ADNP from a VEP-annotated variant file.
# Script version of ADNP_setid_prep_with_domains.ipynb (same variant-set logic).
#
# Gene-level sets:   ADNP_LOF, ADNP_nonsyn (excluding LoF), ADNP_CADD (CADD PHRED >= 20)
# Domain-level sets: ADNP_D1, ADNP_D2 ... (non-synonymous variants within each domain)
#
# Used for all cohorts (GP2, AMP-PD, UKBB).
#
# Usage:
#   python3 2_setid_prep_with_domains.py <VEP_file> <gene_bed> <domain_csv> <output.SETID>
# ==============================================================================
import sys
import pandas as pd

if len(sys.argv) != 5:
    sys.exit("Usage: python3 2_setid_prep_with_domains.py <VEP_file> <gene_bed> <domain_csv> <output.SETID>")
vep_path, bed_path, dom_path, output_path = sys.argv[1:5]

print(">>> [1/5] LOADING AND CLEANING ARCHITECTURE FILES...")
genes_df = pd.read_csv(bed_path, sep="\t", header=None)
genes_df.columns = ["Chromosome", "Start", "End", "Transcript_ID", "Gene"]
genes_df['Chromosome'] = genes_df['Chromosome'].astype(str).str.replace('^chr', '', regex=True).str.strip()
genes_df['Gene'] = genes_df['Gene'].astype(str).str.strip()
print(f"    - Genes Loaded: {len(genes_df)} rows.")

domains_df = pd.read_csv(dom_path)
domains_df.columns = domains_df.columns.str.strip()
domains_df['Chromosome'] = domains_df['Chromosome'].astype(str).str.replace('^chr', '', regex=True).str.strip()
domains_df = domains_df[domains_df['Gene'].astype(str).str.strip().isin(genes_df['Gene'])]  # domains of genes in the BED only

print("\n>>> [2/5] LOADING VEP DATA...")
with open(vep_path) as f:
    for i, line in enumerate(f):
        if line.startswith("#Uploaded_variation"):
            cols = line.lstrip("#").rstrip("\n").split("\t")
            header_row = i
            break

VEP_df = pd.read_csv(vep_path, sep="\t", skiprows=header_row + 1, names=cols, comment='#', low_memory=False)
loc = VEP_df['Location'].str.replace('^chr', '', regex=True).str.split(':', expand=True)
VEP_df['Chromosome'] = loc[0].astype(str).str.strip()
VEP_df['Position'] = loc[1].str.split('-', expand=True)[0].astype(int)
VEP_df['CADD_PHRED'] = pd.to_numeric(VEP_df['Extra'].str.extract(r'CADD_PHRED=([^;]+)')[0], errors='coerce')
print(f"    - Variants Loaded: {len(VEP_df)}.")

print("\n>>> [3/5] APPLYING FILTERS...")
lof_terms = ['stop_gained', 'frameshift_variant', 'start_lost', 'stop_lost', 'splice_acceptor_variant',
             'splice_donor_variant', 'transcript_ablation', 'exon_loss_variant']
nonsyn_terms = ['missense_variant', 'inframe_insertion', 'inframe_deletion', 'stop_retained_variant',
                'start_retained_variant', 'protein_altering_variant', 'coding_sequence_variant', 'splice_region_variant']

mask_lof = VEP_df['Consequence'].str.contains('|'.join(lof_terms), regex=True)
mask_ns = (VEP_df['Consequence'].str.contains('|'.join(nonsyn_terms), regex=True)
           & ~mask_lof & ~VEP_df['Consequence'].str.contains('synonymous_variant'))
mask_cadd = VEP_df['CADD_PHRED'] >= 20

print("\n>>> [4/5] GENERATING EXTENDED SETID FILE...")
unique_setid_lines = set()
clean_genes = genes_df[['Chromosome', 'Start', 'End', 'Gene']].copy()

domains_df['Genomic_Start'] = pd.to_numeric(domains_df['Genomic_Start'], errors='coerce')
domains_df['Genomic_End'] = pd.to_numeric(domains_df['Genomic_End'], errors='coerce')
domains_df['domain_count'] = domains_df.groupby('Gene').cumcount() + 1
clean_domains = domains_df[['Chromosome', 'Genomic_Start', 'Genomic_End', 'Gene', 'domain_count', 'Domain_Name']].copy()

# --- A. GENE LEVEL (LOF, NS, CADD) ---
masks = {'LOF': mask_lof, 'nonsyn': mask_ns, 'CADD': mask_cadd}
for label, mask in masks.items():
    vars_subset = VEP_df[mask][['Uploaded_variation', 'Chromosome', 'Position']].copy()
    merged_g = vars_subset.merge(clean_genes, on='Chromosome', how='inner')
    hits_g = merged_g.loc[(merged_g['Position'] >= merged_g['Start']) & (merged_g['Position'] <= merged_g['End'])]
    for _, row in hits_g.iterrows():
        gene = row['Gene']
        unique_setid_lines.add(f"{gene}_{label}\t{row['Uploaded_variation']}\t{gene}\tWhole_Gene_{label}\n")

# --- B. DOMAIN LEVEL (NS ONLY) ---
vars_ns = VEP_df[mask_ns][['Uploaded_variation', 'Chromosome', 'Position']].copy()
merged_d = vars_ns.merge(clean_domains, on='Chromosome', how='inner')
hits_d = merged_d.loc[(merged_d['Position'] >= merged_d['Genomic_Start']) & (merged_d['Position'] <= merged_d['Genomic_End'])]

if hits_d.empty:
    print("    ! Warning: No Domain hits found. Check coordinate overlap.")
else:
    for _, row in hits_d.iterrows():
        gene = str(row['Gene'])
        setid = f"{gene[:11]}_D{int(row['domain_count'])}"
        clean_dom = str(row['Domain_Name']).strip().replace(" ", "_").replace(",", "").replace(";", "")
        unique_setid_lines.add(f"{setid}\t{row['Uploaded_variation']}\t{gene}\t{clean_dom}\n")

# Lines are written sorted so the file is identical between runs
with open(output_path, "w") as out:
    for line in sorted(unique_setid_lines):
        out.write(line)

print(f"\n>>> [5/5] SUCCESS! {len(unique_setid_lines)} unique lines written to {output_path}")
