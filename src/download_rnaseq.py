import subprocess
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[1]
OUTPUT_DIR = PROJECT_ROOT / "data" / "raw" / "rna_seq" / "files"

#Download RNA-seq expression data using gdc-client
def download_rnaseq():
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    
    result = subprocess.run(
        [
            "gdc-client", "download",
            "-m", str(OUTPUT_DIR / "manifest_rnaseq.txt"),
            "--n-processes", "4"
        ],
        cwd=OUTPUT_DIR,
        capture_output=True,
        text=True
    )
    
    print("STDOUT:", result.stdout)
    print("STDERR:", result.stderr)
    print("Exit code:", result.returncode)
