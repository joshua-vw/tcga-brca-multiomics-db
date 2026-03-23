import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import pandas as pd
import requests

rnaseq_mapping = pd.read_csv(snakemake.input.rnaseq_mapping, sep="\t")  # noqa: F821
case_ids = rnaseq_mapping["cases.case_id"].tolist()

response = requests.post(
    "https://api.gdc.cancer.gov/files",
    json={
        "filters": {
            "op": "and",
            "content": [
                {"op": "in",  "content": {"field": "cases.case_id",          "value": case_ids}},
                {"op": "=",   "content": {"field": "experimental_strategy",   "value": "Methylation Array"}},
                {"op": "=",   "content": {"field": "platform",                "value": "illumina human methylation 450"}},
                {"op": "=",   "content": {"field": "data_format",             "value": "TXT"}},
            ],
        },
        "fields": "file_id,file_name,cases.case_id",
        "size": 20,
    },
)
response.raise_for_status()

mapping = pd.DataFrame([
    {
        "file_UUID":      hit["file_id"],
        "aliquot_UUID":   hit["file_name"],
        "cases.case_id":  hit["cases"][0]["case_id"],
    }
    for hit in response.json()["data"]["hits"]
])

mapping.to_csv(snakemake.output[0], sep="\t", index=False)  # noqa: F821
