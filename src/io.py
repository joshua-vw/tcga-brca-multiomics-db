import pandas as pd
from pathlib import Path
import requests
import subprocess
import tarfile

PROJECT_ROOT = Path(__file__).resolve().parents[1]

###################################################
#Reading in local files
###################################################

#Input path as a String and Read into a DataFrame.
def read_table(path):
    path = Path(path)
    if not path.is_absolute():
        path = PROJECT_ROOT / path

    if path.suffix.lower() in [".xlsx", ".xls"]:
        return pd.read_excel(path)
    
    sep = "\t" if path.suffix.lower() == ".tsv" else ","
    return pd.read_csv(path, sep=sep)


###################################################
#Downloading RNA-seq Data
###################################################

#Download RNA-seq expression data using gdc-client
def download_rnaseq():
    OUTPUT_DIR = PROJECT_ROOT / "data" / "raw" / "rna_seq" / "files"
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    
    result = subprocess.run(
        [
            "gdc-client", "download",
            "-m", str(PROJECT_ROOT / "data" / "raw" / "rna_seq"  / "manifest_rnaseq.txt"),
            "--n-processes", "4"
        ],
        cwd=OUTPUT_DIR,
        capture_output=True,
        text=True
    )
    
    print("STDOUT:", result.stdout)
    print("STDERR:", result.stderr)
    print("Exit code:", result.returncode)


# Map RNA-seq file UUIDs to case_IDs using GDC API.
def map_rnaseq(manifest):
    response = requests.post("https://api.gdc.cancer.gov/files", json={
        "filters": {"op": "in", "content": {"field": "file_id", "value": manifest["id"].tolist()}},
        "fields": "file_id,cases.case_id",
        "size": 20
    })

    rnaseq_mapping = pd.DataFrame([
    {"id": h["file_id"], "cases.case_id": h["cases"][0]["case_id"]}
    for h in response.json()["data"]["hits"]
    ])

    return rnaseq_mapping


    

###################################################
#Downloading Methylation data
###################################################

#Download Methylation Expression Data
def download_methylation(methylation_mapping):
    manifest_df = pd.DataFrame({
    "id": methylation_mapping["file_UUID"],
    "filename": methylation_mapping["aliquot_UUID"],
    "md5": "",       # leave blank, gdc-client handles verification
    "size": "",      # leave blank
    "state": "released"
    })

    OUTPUT_DIR = PROJECT_ROOT / "data" / "raw" / "methylation" / "files"
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    manifest_path = OUTPUT_DIR / "methylation_manifest.txt"
    manifest_df.to_csv(manifest_path, sep="\t", index=False)

    result = subprocess.run(
        [
            "gdc-client", "download",
            "-m", str(manifest_path),
            "-d", str(OUTPUT_DIR)
        ],
        capture_output=True,
        text=True
    )

    print("STDOUT:", result.stdout)
    print("STDERR:", result.stderr)
    print("Exit code:", result.returncode)


#Map case_IDs to methylation file UUIDs using GDC API.
def map_methylation(rnaseq_mapping):
    case_ids: list[str] = rnaseq_mapping["cases.case_id"].tolist()
    response = requests.post(
        "https://api.gdc.cancer.gov/files",
        json={
            "filters": {
                "op": "and",
                "content": [
                    {
                        "op": "in",
                        "content": {
                            "field": "cases.case_id",
                            "value": case_ids
                        }
                    },
                    {
                        "op": "=",
                        "content": {
                            "field": "experimental_strategy",
                            "value": "Methylation Array"
                        }
                    },
                    
                    {
                        "op": "=",
                        "content": {
                            "field": "platform",
                            "value": "illumina human methylation 450"
                        }
                    },
                    
                    {
                        "op": "=",
                        "content": {
                            "field": "data_format",
                            "value": "TXT"
                        }
                    }
                ]
            },
            "fields": "file_id,file_name,cases.case_id",
            "size": 20
        }
    )


    rows = [
    {
        "methylation_file_id": hit["file_id"],
        "file_name": hit["file_name"],
        "case_id": hit["cases"][0]["case_id"]
    }
    for hit in response.json()["data"]["hits"]
    ]

    methylation_mapping = pd.DataFrame(rows)

    return methylation_mapping



#Download the Illumina 450k annotation file (contains probe locations and other metadata). And use R to extract Locations.rda, Islands.UCSC.rda and other.rda as CSV files
def download_illumina450k():
    url = "https://bioconductor.org/packages/release/data/annotation/src/contrib/IlluminaHumanMethylation450kanno.ilmn12.hg19_0.6.1.tar.gz"

    response = requests.get(url)
    annotation_path = PROJECT_ROOT / "data/raw/methylation/annotation/illumina_450k_manifest.tar.gz"
    annotation_path.parent.mkdir(parents=True, exist_ok=True)

    with open(annotation_path, "wb") as f:
        f.write(response.content)

    # Extract tar.gz
    with tarfile.open(annotation_path, "r:gz") as tar:
        tar.extractall(annotation_path.parent)

    # Convert .rda files to CSVs via Rscript
    rda_base = annotation_path.parent / "IlluminaHumanMethylation450kanno.ilmn12.hg19/data"
    out = annotation_path.parent

    for name in ["Locations", "Islands.UCSC", "Other"]:
        subprocess.run([
            "Rscript", "-e",
            f"data <- get(load('{rda_base}/{name}.rda')); write.csv(as.data.frame(data), '{out}/{name.lower().replace('.ucsc', '')}.csv')"
        ])

def read_probe_location():
    # Load annotation files
    locations = pd.read_csv(
        PROJECT_ROOT / "data/raw/methylation/annotation/locations.csv",
        index_col=0  # probe_id is the row index
    )

    islands = pd.read_csv(
        PROJECT_ROOT / "data/raw/methylation/annotation/islands.csv",
        index_col=0
    )

    # Join them together on probe_id
    annotation = locations.join(islands, how="left")
    annotation.index.name = "probe_id"
    annotation = annotation.reset_index()


    other = pd.read_csv(
        PROJECT_ROOT / "data/raw/methylation/annotation/other.csv",
        usecols=["Unnamed: 0", "UCSC_RefGene_Name", "UCSC_RefGene_Group"]
    ).rename(columns={"Unnamed: 0": "probe_id"})

    print(other.head())

    annotation = annotation.merge(other, on="probe_id", how="left")

    return annotation