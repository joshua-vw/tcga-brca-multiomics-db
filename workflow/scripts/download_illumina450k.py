import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import subprocess
import tarfile
import requests

URL = "https://bioconductor.org/packages/release/data/annotation/src/contrib/IlluminaHumanMethylation450kanno.ilmn12.hg19_0.6.1.tar.gz"

annotation_dir = Path("data/raw/methylation/annotation")
annotation_dir.mkdir(parents=True, exist_ok=True)

archive = annotation_dir / "illumina_450k_manifest.tar.gz"

response = requests.get(URL)
response.raise_for_status()
archive.write_bytes(response.content)

with tarfile.open(archive, "r:gz") as tar:
    tar.extractall(annotation_dir)

rda_base = annotation_dir / "IlluminaHumanMethylation450kanno.ilmn12.hg19" / "data"

# snakemake.output has named keys matching the Snakefile: locations, islands, other
outputs = {
    "Locations":    snakemake.output.locations,   # noqa: F821
    "Islands.UCSC": snakemake.output.islands,     # noqa: F821
    "Other":        snakemake.output.other,        # noqa: F821
}

for rda_name, csv_path in outputs.items():
    subprocess.run(
        [
            "Rscript", "-e",
            f"data <- get(load('{rda_base}/{rda_name}.rda')); "
            f"write.csv(as.data.frame(data), '{csv_path}')",
        ],
        check=True,
    )
