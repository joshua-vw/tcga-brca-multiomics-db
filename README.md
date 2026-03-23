# From Research Question to Relational Schema
### Multi-Omic Database Design for Clinical and Genomic Integration in TCGA-BRCA

📄 [Project Overview & ER Diagram](docs/overview.pdf)

---

## Overview

This project explores how a targeted research question can guide the integration of heterogeneous clinical datasets and inform the design of a structured, queryable database schema. Beginning with clinical data and RNA-seq gene expression files from the TCGA-BRCA breast cancer cohort, all data integration decisions — including the acquisition of matched DNA methylation array data and the construction of a probe-to-gene annotation bridge — are shaped by a single research question:

> Among genes differentially expressed between early and late stage breast cancer, to what extent are those expression differences accompanied by inverse changes in promoter CpG methylation?

The resulting schema is modelled in Chen entity-relationship notation and normalised around individual genes and probes as discrete queryable entities, compatible with columnar data warehouse platforms such as Snowflake, BigQuery, or Redshift.

---

## Tech Stack

`Python` `Snakemake` `R` `GDC API` `Pandas` `Chen ER Notation` `Conda`

---

## Data Sources

| Source | Description |
|---|---|
| TCGA-BRCA Clinical TSV | 1,098 patients, 201 variables, 75 selected |
| STAR-Counts RNA-seq | 20 tumour samples, ~60,000 genes |
| Illumina 450k Methylation Array | 13 matched samples via GDC API |
| Illumina 450k Manifest | Probe-to-gene annotation reference |

---

## Key Design Decisions

- `case_id` as the primary join key linking clinical, expression, and methylation data across modalities
- Probe-gene relationships modelled as a many-to-many associative entity, filtered to promoter regions (TSS200, TSS1500, 5'UTR, 1stExon)
- Expression and methylation values stored as separate normalised entities rather than embedded in a flat clinical table
- 75 of 201 clinical variables manually reviewed and selected for schema relevance

---

## Pipeline

All code is managed via Snakemake for reproducibility, explicit dependency management, and re-execution on new samples without manual intervention.

### Dependencies

| Tool | Version |
|---|---|
| GDC Client | v2.3 |
| R | v4.5.3 |
| S4Vectors | v0.48.0 |
| conda | v26.1.1 |
| pandas | v3.0.1 |
| numpy | v2.4.3 |
| requests | v2.32.5 |
| snakemake | v9.6.2 |

Install dependencies via conda:

```bash
conda env create -f environment.yml
conda activate tcga-brca-multiomics-env
```

### Running the Pipeline

```bash
snakemake --cores 1
```

---

## Author

**Joshua Virani-Wall**  
[github.com/joshua-vw](https://github.com/joshua-vw)
