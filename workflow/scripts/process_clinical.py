import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import pandas as pd
from src.reformat_clinical import drop_fully_missing, drop_irrelevant_columns, filter_clinical_rows

clin               = pd.read_csv(snakemake.input.clinical,       sep="\t")  # noqa: F821
relevant_attrs     = pd.read_csv(snakemake.input.relevant_attrs, sep="\t")  # noqa: F821
rnaseq_mapping     = pd.read_csv(snakemake.input.rnaseq_mapping, sep="\t")  # noqa: F821
methylation_mapping = pd.read_csv(snakemake.input.methylation_mapping, sep="\t")  # noqa: F821

clin = drop_fully_missing(clin)
clin = drop_irrelevant_columns(clin, relevant_attrs)
clin = filter_clinical_rows(clin, rnaseq_mapping, methylation_mapping)

clin.to_csv(snakemake.output[0], sep="\t", index=False)  # noqa: F821
