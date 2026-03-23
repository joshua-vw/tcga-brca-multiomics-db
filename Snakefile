rule all:
    input:
        "data/processed/clinical.tsv",
        "data/processed/rnaseq_mapping.tsv",
        "data/processed/methylation_mapping.tsv",
        "data/processed/probe_gene_bridge.tsv",
        "data/raw/rna_seq/files/.download_complete",
        "data/raw/methylation/files/.download_complete",


# ──────────────────────────────────────────────
# RNA-seq
# ──────────────────────────────────────────────

rule download_rnaseq:
    """Download RNA-seq expression files from GDC using the pre-existing manifest."""
    input:
        manifest="data/raw/rna_seq/manifest_rnaseq.txt",
    output:
        touch("data/raw/rna_seq/files/.download_complete"),
    shell:
        "gdc-client download -m {input.manifest} --n-processes 4 -d data/raw/rna_seq/files"


rule map_rnaseq:
    """Query GDC API to map RNA-seq file UUIDs → case IDs, then join with manifest."""
    input:
        manifest="data/raw/rna_seq/manifest_rnaseq.txt",
    output:
        "data/processed/rnaseq_mapping.tsv",
    script:
        "workflow/scripts/map_rnaseq.py"


# ──────────────────────────────────────────────
# Methylation
# ──────────────────────────────────────────────

rule map_methylation:
    """Query GDC API for Illumina 450K methylation files for the RNA-seq cohort."""
    input:
        rnaseq_mapping="data/processed/rnaseq_mapping.tsv",
    output:
        "data/processed/methylation_mapping.tsv",
    script:
        "workflow/scripts/map_methylation.py"


rule download_methylation:
    """Build a GDC manifest from the mapping and download methylation files."""
    input:
        methylation_mapping="data/processed/methylation_mapping.tsv",
    output:
        touch("data/raw/methylation/files/.download_complete"),
    script:
        "workflow/scripts/download_methylation.py"


rule download_illumina450k:
    """Download Illumina 450K annotation from Bioconductor and convert RDA → CSV."""
    output:
        locations="data/raw/methylation/annotation/locations.csv",
        islands="data/raw/methylation/annotation/islands.csv",
        other="data/raw/methylation/annotation/other.csv",
    script:
        "workflow/scripts/download_illumina450k.py"


# ──────────────────────────────────────────────
# Probe-gene bridge
# ──────────────────────────────────────────────

rule build_probe_gene_bridge:
    """Expand probe annotations into one-row-per-probe-gene-pair and filter to promoters."""
    input:
        locations="data/raw/methylation/annotation/locations.csv",
        islands="data/raw/methylation/annotation/islands.csv",
        other="data/raw/methylation/annotation/other.csv",
    output:
        "data/processed/probe_gene_bridge.tsv",
    script:
        "workflow/scripts/build_probe_gene_bridge.py"


# ──────────────────────────────────────────────
# Clinical
# ──────────────────────────────────────────────

rule process_clinical:
    """Filter and curate TCGA clinical data to the matched RNA-seq + methylation cohort."""
    input:
        clinical="data/raw/clinical/clinical.tsv",
        relevant_attrs="data/processed/relevant_clinical_attributes.tsv",
        rnaseq_mapping="data/processed/rnaseq_mapping.tsv",
        methylation_mapping="data/processed/methylation_mapping.tsv",
    output:
        "data/processed/clinical.tsv",
    script:
        "workflow/scripts/process_clinical.py"
