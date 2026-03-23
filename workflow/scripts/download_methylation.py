import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import subprocess
import pandas as pd

mapping = pd.read_csv(snakemake.input.methylation_mapping, sep="\t")  # noqa: F821

manifest_df = pd.DataFrame({
    "id":       mapping["file_UUID"],
    "filename": mapping["aliquot_UUID"],
    "md5":      "",
    "size":     "",
    "state":    "released",
})

output_dir = Path("data/raw/methylation/files")
output_dir.mkdir(parents=True, exist_ok=True)

manifest_path = output_dir / "methylation_manifest.txt"
manifest_df.to_csv(manifest_path, sep="\t", index=False)

result = subprocess.run(
    ["gdc-client", "download", "-m", str(manifest_path), "-d", str(output_dir)],
    capture_output=True,
    text=True,
)
print("STDOUT:", result.stdout)
print("STDERR:", result.stderr)

if result.returncode != 0:
    raise RuntimeError(f"gdc-client failed (exit {result.returncode})")

# Snakemake touch() handles creating the sentinel file
