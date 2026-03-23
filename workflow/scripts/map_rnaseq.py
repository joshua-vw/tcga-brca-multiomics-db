import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import pandas as pd
import requests

manifest = pd.read_csv(snakemake.input.manifest, sep="\t")  # noqa: F821

response = requests.post(
    "https://api.gdc.cancer.gov/files",
    json={
        "filters": {
            "op": "in",
            "content": {"field": "file_id", "value": manifest["id"].tolist()},
        },
        "fields": "file_id,cases.case_id",
        "size": 20,
    },
)
response.raise_for_status()

mapping = pd.DataFrame([
    {"id": h["file_id"], "cases.case_id": h["cases"][0]["case_id"]}
    for h in response.json()["data"]["hits"]
])

manifest = manifest.rename(columns={"id": "file_UUID", "filename": "aliquot_UUID"})
mapping = mapping.rename(columns={"id": "file_UUID"})
mapping = mapping.merge(manifest[["file_UUID", "aliquot_UUID"]], on="file_UUID")
mapping = mapping[["file_UUID", "aliquot_UUID", "cases.case_id"]]

mapping.to_csv(snakemake.output[0], sep="\t", index=False)  # noqa: F821
