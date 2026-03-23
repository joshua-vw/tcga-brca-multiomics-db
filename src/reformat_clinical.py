from pathlib import Path
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[1]
MISSING_SENTINELS = {"'--", "--", "NA", "N/A", ""}

#Drop all columns with 100% missing values
def drop_fully_missing(df, sentinels=MISSING_SENTINELS):
    sentinel_mask = df.apply(lambda col: col.astype(str).isin(sentinels))
    total_missing = df.isna() | sentinel_mask
    all_missing_cols = total_missing.columns[total_missing.all()].tolist()
    return df.drop(columns=all_missing_cols)

#Drop irrelevant columns who's value in column "Location in Conceptual Model" in NA
def drop_irrelevant_columns(clin, relevant_clincial_attributes):
    cols_to_drop = relevant_clincial_attributes.loc[
        relevant_clincial_attributes["Location in Conceptual Model"].isna(),
        "Clinical Column Name"
    ].tolist()
    clin = clin.drop(columns=[c for c in cols_to_drop if c in clin.columns])
    print(f"Dropped {len(cols_to_drop)} irrelevant columns. Remaining: {clin.shape[1]}")
    return clin

# Filter clinical data to only those cases with both expression and methylation data.
def filter_clinical_rows(clin, rnaseq_mapping, methylation_mapping):   
    shared_ids = set(rnaseq_mapping["cases.case_id"]) & set(methylation_mapping["cases.case_id"])
    clin = clin[clin["cases.case_id"].isin(shared_ids)]
    return (clin)


