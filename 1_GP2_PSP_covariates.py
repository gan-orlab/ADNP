# -*- coding: utf-8 -*-
import pandas as pd
import numpy as np

# ------------- PATHS -------------
BASE_PATH = "/config/workspace/gp2_tier2_eu_release12"
TABULAR_PATH = f"{BASE_PATH}/clinical_data/master_key_release12_final_vwb.csv"
WGS_PATH = f"{BASE_PATH}/wgs/dragen_joint_calling"
# ---------------------------------

# 1. Read Data
print(f"Reading clinical data from: {TABULAR_PATH}")
df = pd.read_csv(TABULAR_PATH, low_memory=False)

# 2. Define Phenotype Status (Excluding Genetically Enriched)
is_case = (
    df["GP2_phenotype"].isin(["PSP", "Affected_PSP"]) &
    ~df["study_type"].eq("Genetically Enriched")
)

is_ctrl = (
    df["GP2_phenotype"].isin(["Control", "Population Control", "Unaffected"]) &
    ~df["study_type"].eq("Genetically Enriched")
)

df["Status"] = np.nan
df.loc[is_case, "Status"] = 2
df.loc[is_ctrl, "Status"] = 1

# 3. Base Filters (WGS, Status, AMP-PD excluded)
WGS_df = df[
    (df["wgs"] == 1) & 
    (df["Status"].notna()) & 
    (df["amppd"] != 1)
].copy()

# 4. Age and Sex Logic
# Proxy cascade: Collection -> Diagnosis -> Onset -> Death
WGS_df["Age"] = WGS_df["age_at_sample_collection"].fillna(
    WGS_df["age_at_diagnosis"]
).fillna(
    WGS_df["age_of_onset"]
).fillna(
    WGS_df["age_at_death"]
)
WGS_df["AAO"] = WGS_df["age_of_onset"]
WGS_df = WGS_df.dropna(subset=['Age'])

sex_mapping = {"Female": 2, "Male": 1}
WGS_df["Sex"] = WGS_df["biological_sex_for_qc"].map(sex_mapping)
WGS_df = WGS_df.dropna(subset=["Sex"])
WGS_df["Sex"] = WGS_df["Sex"].astype(int)
WGS_df["Status"] = WGS_df["Status"].astype(int)

# 5. Format base columns
WGS_df["FID"] = WGS_df["GP2ID"]
WGS_df["IID"] = WGS_df["GP2ID"]
base_cols = ["FID", "IID", "wgs_label", "Sex", "Age", "AAO", "Status"]
WGS_df = WGS_df[base_cols].rename(columns={"wgs_label": "Ancestry"})

# 6. Ancestry specific processing - across all available ancestries
ancestries = ["AFR", "AJ", "AMR", "CAS", "EAS", "EUR", "MDE", "SAS", "CAH"]

for ancestry in ancestries:
    print("============================================")
    print(f"PROCESSING: {ancestry} for PSP")

    ancestry_df = WGS_df[WGS_df["Ancestry"] == ancestry].copy()
    if ancestry_df.empty:
        print(f"No samples for {ancestry}, skipping.")
        continue
        
    ancestry_df.drop(columns=["Ancestry"], inplace=True)
    print(f"Total WGS samples in {ancestry} (Cases & Controls): {len(ancestry_df):,}")
    print(f"  - Cases (Status=2): {len(ancestry_df[ancestry_df['Status'] == 2]):,}")
    print(f"  - Controls (Status=1): {len(ancestry_df[ancestry_df['Status'] == 1]):,}")

    # Merge PCs
    pcs_path = f"{WGS_PATH}/pcs/{ancestry}/{ancestry}_release12.eigenvec"
    try:
        pcs_df = pd.read_csv(pcs_path, sep="\t", usecols=range(1, 12))
        pcs_df.columns = ['IID'] + [f'pc{i}' for i in range(1, 11)]
        cov_df = pd.merge(ancestry_df, pcs_df, on="IID", how="inner")
        print(f"Merged PCs. Samples remaining: {len(cov_df)}")
    except FileNotFoundError:
        print(f"PC file not found at {pcs_path}, skipping {ancestry}.")
        continue

    # Apply Greedy Relatedness Filter
    rel_path = f"{WGS_PATH}/related_samples/{ancestry}/{ancestry}_release12.related"
    try:
        related_df = pd.read_csv(rel_path, sep=",", comment='#', header=None)
        samples_to_remove = set()
        pairs = related_df.iloc[:, [1, 3]].values.astype(str)
        
        # Relatedness checked only when both individuals are in the dataset
        valid_samples = set(cov_df["IID"])
        related_pairs = [
            set(pair) for pair in pairs 
            if pair[0] != pair[1] and pair[0] in valid_samples and pair[1] in valid_samples
        ]
        
        while related_pairs:
            counts = {}
            for pair in related_pairs:
                for sample in pair:
                    counts[sample] = counts.get(sample, 0) + 1
            
            worst_offender = max(counts, key=counts.get)
            samples_to_remove.add(worst_offender)
            related_pairs = [p for p in related_pairs if worst_offender not in p]
            
        cov_df = cov_df[~cov_df["IID"].isin(samples_to_remove)]
        print(f"Greedy relatedness: {len(samples_to_remove)} individuals removed.")
    except FileNotFoundError:
        print(f"Relatedness file not found for {ancestry}, proceeding without relatedness filtering.")

    # Reorder columns to include both Age and AAO
    final_cols = ['FID', 'IID', 'Sex', 'Age', 'AAO', 'Status'] + [f'pc{i}' for i in range(1, 11)]
    cov_df = cov_df[final_cols]
    
    # Save to file
    out_path = f"/config/covar/covar_{ancestry}_PSP.txt"
    try:
        cov_df.to_csv(out_path, sep="\t", index=False, na_rep="NA")
        print(f"Successfully saved covar for {ancestry} to: {out_path} with shape {cov_df.shape}")
    except OSError as e:
        print(f"Error saving to {out_path}: {e}")
